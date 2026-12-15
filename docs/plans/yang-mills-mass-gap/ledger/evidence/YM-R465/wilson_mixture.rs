use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{heat_bath, Quaternion};

const R465_SEED_BASE: u64 = 9_465_000_000;
const LABEL_XOR: u64 = 0x81aa_38f0_986d_4b57;
const REFRESH_XOR: u64 = 0x637d_21be_1744_a905;
const UPDATES_PER_BARRIER: usize = 4;

#[derive(Clone, Copy)]
enum Mode {
    Full,
    Joint,
}

struct Mark {
    site: usize,
    face: usize,
    boundary: [usize; 4],
}

fn marked_faces(cell: &Cell, torus: &Torus) -> Vec<Mark> {
    cell.offsets
        .iter()
        .map(|&offset| {
            let x = stack_coordinates(cell.sides, cell.first + offset);
            let site = torus.site_index(&x);
            Mark {
                site,
                face: stack_face(torus, &x),
                boundary: torus.plaquette_links(site, 0, 1),
            }
        })
        .collect()
}

fn set_target_weight(lattice: &mut Lattice, marks: &[Mark], value: f64) -> Result<(), String> {
    let weights = lattice
        .plaquette_sign
        .as_mut()
        .ok_or("deleted stage must be installed before setting endpoint weights")?;
    for mark in marks {
        weights[mark.face] = value;
    }
    Ok(())
}

fn weight(minus: bool) -> f64 {
    if minus {
        -1.0
    } else {
        1.0
    }
}

enum MixtureUpdates {
    Cpu,
    #[cfg(feature = "cuda")]
    Gpu([GpuLattice; 2]),
}

impl MixtureUpdates {
    fn new(backend: &str, lattice: &mut Lattice, marks: &[Mark]) -> Result<Self, String> {
        match backend {
            "cpu" => Ok(Self::Cpu),
            "gpu" => {
                #[cfg(feature = "cuda")]
                {
                    set_target_weight(lattice, marks, 1.0)?;
                    let plus = GpuLattice::from_cpu(lattice)?;
                    set_target_weight(lattice, marks, -1.0)?;
                    let minus = GpuLattice::from_cpu(lattice)?;
                    set_target_weight(lattice, marks, 0.0)?;
                    Ok(Self::Gpu([plus, minus]))
                }
                #[cfg(not(feature = "cuda"))]
                {
                    let _ = (lattice, marks);
                    Err("gpu requires a build with the cuda feature".into())
                }
            }
            _ => Err("backend must be gpu or cpu".into()),
        }
    }

    fn advance(
        &mut self,
        lattice: &mut Lattice,
        marks: &[Mark],
        minus: bool,
    ) -> Result<(), String> {
        match self {
            Self::Cpu => {
                set_target_weight(lattice, marks, weight(minus))?;
                for _ in 0..UPDATES_PER_BARRIER {
                    lattice.update(OVERRELAX);
                }
                set_target_weight(lattice, marks, 0.0)?;
            }
            #[cfg(feature = "cuda")]
            Self::Gpu(handles) => {
                let gpu = &mut handles[usize::from(minus)];
                if gpu.sweep != lattice.sweep {
                    return Err("active device handle has an inconsistent sweep counter".into());
                }
                for _ in 0..UPDATES_PER_BARRIER {
                    gpu.update(OVERRELAX)?;
                }
                gpu.download_into(&mut lattice.links)?;
                lattice.sweep = gpu.sweep;
            }
        }
        Ok(())
    }

    fn commit_refresh(
        &mut self,
        lattice: &Lattice,
        before: bool,
        after: bool,
        mode: Mode,
    ) -> Result<(), String> {
        match self {
            Self::Cpu => {
                let _ = (lattice, before, after, mode);
            }
            #[cfg(feature = "cuda")]
            Self::Gpu(handles) => {
                if before != after || matches!(mode, Mode::Joint) {
                    let next = &mut handles[usize::from(after)];
                    next.upload(&lattice.links)?;
                    next.sweep = lattice.sweep;
                }
            }
        }
        Ok(())
    }
}

fn log_q(argument: f64) -> Result<f64, String> {
    if !argument.is_finite() || argument < 0.0 {
        return Err("conditional staple has an invalid norm".into());
    }
    let y = (0.5 * argument).powi(2);
    let mut term = 1.0;
    let mut sum = 1.0;
    for order in 1..=128 {
        let k = f64::from(order);
        term *= y / (k * (k + 1.0));
        sum += term;
        let ratio = y / ((k + 1.0) * (k + 2.0));
        // Bound all terms after the current one by a geometric tail.
        if ratio < 1.0 && term * ratio / (1.0 - ratio) <= 0.5 * f64::EPSILON * sum {
            return Ok(sum.ln());
        }
    }
    Err("positive conditional weight series did not converge".into())
}

fn logistic(log_odds: f64) -> Result<f64, String> {
    if !log_odds.is_finite() {
        return Err("Gibbs log odds are nonfinite".into());
    }
    if log_odds >= 0.0 {
        Ok(1.0 / (1.0 + (-log_odds).exp()))
    } else {
        let exp = log_odds.exp();
        Ok(exp / (1.0 + exp))
    }
}

struct GibbsDraw {
    after: bool,
    uniform: f64,
    posterior: f64,
    endpoint_staples: Vec<[Quaternion; 2]>,
}

fn draw_label(
    lattice: &Lattice,
    marks: &[Mark],
    epoch: u32,
    mode: Mode,
    bias: f64,
) -> Result<GibbsDraw, String> {
    let mut log_odds = bias;
    let mut endpoint_staples = Vec::new();
    for mark in marks {
        let [marked, next, opposite, last] = mark.boundary;
        let u = &lattice.links;
        let detour = u[next].mul(u[opposite].conj()).mul(u[last].conj());
        match mode {
            Mode::Full => {
                log_odds -= 2.0 * lattice.beta * u[marked].mul(detour).half_trace();
            }
            Mode::Joint => {
                // The host weights at a barrier have the target plaquettes deleted.
                let base = lattice.staple(mark.site, 0);
                let plus = base.add(detour);
                let minus = base.add(detour.scale(-1.0));
                log_odds += log_q(lattice.beta * minus.norm_sq().sqrt())?
                    - log_q(lattice.beta * plus.norm_sq().sqrt())?;
                endpoint_staples.push([plus, minus]);
            }
        }
    }
    let posterior = logistic(log_odds)?;
    let mut stream = Stream::new(lattice.seed ^ LABEL_XOR, epoch, 0, lattice.replica);
    let uniform = stream.next_f64_open01();
    if !(0.0 < uniform && uniform < 1.0) {
        return Err("label uniform is outside the open unit interval".into());
    }
    Ok(GibbsDraw {
        after: uniform < posterior,
        uniform,
        posterior,
        endpoint_staples,
    })
}

fn refresh_marked_links(
    lattice: &mut Lattice,
    marks: &[Mark],
    epoch: u32,
    draw: &GibbsDraw,
) -> Result<(), Box<dyn Error>> {
    if draw.endpoint_staples.len() != marks.len() {
        return Err("joint update lacks a conditional staple for each marked link".into());
    }
    let endpoint = usize::from(draw.after);
    for (mark, staples) in marks.iter().zip(&draw.endpoint_staples) {
        let native_link = mark.boundary[0];
        let mut stream = Stream::new(
            lattice.seed ^ REFRESH_XOR,
            epoch,
            u32::try_from(native_link)?,
            lattice.replica,
        );
        // Each conditional staple uses only unmarked links by the R461 incidence check.
        let refreshed = heat_bath(staples[endpoint], lattice.beta, &mut stream);
        let norm = refreshed.norm_sq().sqrt();
        if !norm.is_finite() || (norm - 1.0).abs() > NORM_TOLERANCE {
            return Err(
                format!("invalid joint heat bath at epoch {epoch}, link {native_link}").into(),
            );
        }
        lattice.links[native_link] = refreshed;
    }
    Ok(())
}

fn run() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [cell_arg, mode_arg, replica_arg, backend] = args.as_slice() else {
        return Err("usage: r465-wilson-mixture CELL MODE REPLICA gpu|cpu".into());
    };
    let cell_id: usize = cell_arg.parse()?;
    let bias: f64 = match cell_id {
        0 => 0.0,
        2 => 0.49,
        4 => 0.53,
        5 => 0.86,
        _ => return Err("CELL must be 0, 2, 4, or 5".into()),
    };
    let mode_id: u32 = mode_arg.parse()?;
    let mode = match mode_id {
        0 => Mode::Full,
        1 => Mode::Joint,
        _ => return Err("MODE must be 0 or 1".into()),
    };
    let replica: u32 = replica_arg.parse()?;
    if replica > 3 {
        return Err("REPLICA must be 0 through 3".into());
    }
    let cell = &CELLS[cell_id];
    let Cell {
        sides: [l0, l1, l2, l3],
        beta,
        first,
        burn,
        frames,
        stride,
        ..
    } = *cell;
    if burn % UPDATES_PER_BARRIER != 0 || stride % UPDATES_PER_BARRIER != 0 {
        return Err("burn and stride must be multiples of the field updates per barrier".into());
    }
    let seed = R465_SEED_BASE
        + 10_000 * cell_id as u64
        + 1_000 * u64::from(mode_id)
        + 100 * u64::from(replica);
    let mut minus = replica % 2 == 1;
    let mut lattice = if minus {
        Lattice::cold(&cell.sides, cell.beta, seed, replica)?
    } else {
        Lattice::hot(&cell.sides, cell.beta, seed, replica)?
    };
    lattice.threads = 1;
    let links = install_stage(&mut lattice, cell)?;
    let marks = marked_faces(cell, &lattice.torus);
    let mut updates = MixtureUpdates::new(backend, &mut lattice, &marks)?;
    let offsets = cell
        .offsets
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");

    let started = Instant::now();
    let mut ended_burn = started;
    let mut output = BufWriter::new(io::stdout().lock());
    writeln!(
        output,
        "R465 {cell_id} {mode_id} {replica} {seed} {l0} {l1} {l2} {l3} {beta:.17e} {bias:.17e} {first} {offsets} {burn} {frames} {stride}"
    )?;
    output.flush()?;

    let mut printed = 0;
    let mut refreshes = 0;
    let mut switches = 0;
    for update in (UPDATES_PER_BARRIER..=burn + frames * stride).step_by(UPDATES_PER_BARRIER) {
        updates.advance(&mut lattice, &marks, minus)?;
        let epoch = u32::try_from(update)?;
        if lattice.sweep != u32::try_from(update * (1 + OVERRELAX))? {
            return Err(format!("inconsistent sweep counter at epoch {epoch}").into());
        }
        let draw = draw_label(&lattice, &marks, epoch, mode, bias)?;
        if update > burn {
            refreshes += 1;
            switches += usize::from(minus != draw.after);
            if (update - burn) % stride == 0 {
                let (before, after) = (u8::from(minus), u8::from(draw.after));
                let (uniform, posterior) = (draw.uniform, draw.posterior);
                write_frame(
                    &mut output,
                    &lattice,
                    &links,
                    printed,
                    format_args!(
                        "FRAME {printed} {update} {before} {after} {uniform:.17e} {posterior:.17e}"
                    ),
                )?;
                output.flush()?;
                printed += 1;
            }
        }
        if matches!(mode, Mode::Joint) {
            refresh_marked_links(&mut lattice, &marks, epoch, &draw)?;
        }
        updates.commit_refresh(&lattice, minus, draw.after, mode)?;
        minus = draw.after;
        if update == burn {
            ended_burn = Instant::now();
        }
    }
    if printed != frames || refreshes != frames * stride / UPDATES_PER_BARRIER {
        return Err("incomplete registered frame or refresh schedule".into());
    }
    writeln!(output, "DONE {frames} {refreshes} {switches}")?;
    output.flush()?;
    eprintln!(
        "R465 cell={cell_id} mode={mode_id} replica={replica} backend={backend} seconds={:.3} postburn_frame_seconds={:.6} refreshes={refreshes} switches={switches}",
        started.elapsed().as_secs_f64(),
        ended_burn.elapsed().as_secs_f64() / frames as f64
    );
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("r465-wilson-mixture: {error}");
        std::process::exit(1);
    }
}
