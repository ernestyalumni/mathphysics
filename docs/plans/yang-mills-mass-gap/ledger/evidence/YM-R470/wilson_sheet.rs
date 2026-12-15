use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{heat_bath, Quaternion};

const SHEET_SHAPE: [usize; 4] = [4; 4];
const SHEET_FACES: usize = 16;
const STAGES: usize = SHEET_FACES + 1;
const COLOR_LINKS: usize = 152;
const UPDATE_BLOCK: usize = 4;
const SEED_BASE: u64 = 9_470_000_000;
const LABEL_XOR: u64 = 0x174b_e963_a8c0_536d;
const REFRESH_XOR: u64 = 0x6e15_d028_3c94_fa57;

struct Cell {
    beta: f64,
    bias_slope: f64,
    burn: usize,
    frames: usize,
    stride: usize,
}

const CELLS: [Cell; 3] = [
    Cell {
        beta: 0.0,
        bias_slope: 0.0,
        burn: 64,
        frames: 32,
        stride: 4,
    },
    Cell {
        beta: 0.5,
        bias_slope: 0.0,
        burn: 1024,
        frames: 256,
        stride: 8,
    },
    Cell {
        beta: 2.3898,
        bias_slope: 2.0 / 5.0,
        burn: 4096,
        frames: 512,
        stride: 16,
    },
];

#[derive(Clone, Copy, PartialEq, Eq)]
enum Mode {
    Full,
    Joint,
}

struct SheetFace {
    coordinates: [usize; 4],
    site: usize,
    face: usize,
    color: usize,
    boundary: [usize; 4],
}

fn sheet_faces(torus: &Torus) -> Result<[SheetFace; SHEET_FACES], String> {
    if torus.side_lengths() != SHEET_SHAPE.as_slice() {
        return Err("lattice shape differs from the registered 4^4 box".into());
    }
    let sheet = std::array::from_fn(|j| {
        let coordinates = stack_coordinates(SHEET_SHAPE, j);
        let site = torus.site_index(&coordinates);
        SheetFace {
            coordinates,
            site,
            face: stack_face(torus, &coordinates),
            color: (coordinates[2] + coordinates[3]) % 2,
            boundary: torus.plaquette_links(site, 0, 1),
        }
    });
    let changing: BTreeSet<_> = sheet.iter().map(|entry| entry.face).collect();
    if changing.len() != SHEET_FACES {
        return Err("stack plaquettes are not distinct".into());
    }
    for entry in &sheet {
        let marked = entry.boundary[0];
        let incident = torus.link_coboundary(marked);
        if marked != torus.link_index(entry.site, 0)
            || !incident.contains(&entry.face)
            || incident
                .iter()
                .filter(|face| changing.contains(face))
                .count()
                != 1
        {
            return Err("a marked star must contain exactly its own varying stack face".into());
        }
    }
    Ok(sheet)
}

fn color_links(
    torus: &Torus,
    sheet: &[SheetFace; SHEET_FACES],
    color: usize,
) -> Result<Vec<OutputLink>, String> {
    let targets: Vec<_> = sheet
        .iter()
        .filter(|entry| entry.color == color)
        .map(|entry| entry.coordinates)
        .collect();
    if targets.len() != SHEET_FACES / 2 {
        return Err("registered transverse checkerboard must mark eight links per color".into());
    }
    // The pinned R461 geometry checks disjoint six-plaquette star incidences.
    let sheet_links = sheet.iter().flat_map(|entry| entry.boundary);
    let union = local_links(torus, &targets, sheet_links)?;
    if union.len() != COLOR_LINKS || union.windows(2).any(|pair| pair[0].key >= pair[1].key) {
        return Err("color link union disagrees with the registered geometry".into());
    }
    Ok(union)
}

fn set_sheet_weights(
    lattice: &mut Lattice,
    sheet: &[SheetFace; SHEET_FACES],
    stage: Option<usize>,
) -> Result<(), String> {
    let weights = lattice
        .plaquette_sign
        .as_mut()
        .ok_or("sheet weights have not been initialized")?;
    for (j, entry) in sheet.iter().enumerate() {
        weights[entry.face] = match stage {
            None => 0.0,
            Some(k) if j < k => -1.0,
            Some(_) => 1.0,
        };
    }
    Ok(())
}

enum SheetUpdates {
    Cpu,
    #[cfg(feature = "cuda")]
    Gpu(Vec<GpuLattice>),
}

impl SheetUpdates {
    fn new(
        backend: &str,
        lattice: &mut Lattice,
        sheet: &[SheetFace; SHEET_FACES],
    ) -> Result<Self, String> {
        match backend {
            "cpu" => Ok(Self::Cpu),
            "gpu" => {
                #[cfg(feature = "cuda")]
                {
                    let mut stages = Vec::with_capacity(STAGES);
                    for stage in 0..STAGES {
                        set_sheet_weights(lattice, sheet, Some(stage))?;
                        stages.push(GpuLattice::from_cpu(lattice)?);
                    }
                    set_sheet_weights(lattice, sheet, None)?;
                    Ok(Self::Gpu(stages))
                }
                #[cfg(not(feature = "cuda"))]
                {
                    let _ = (lattice, sheet);
                    Err("gpu requires a build with the cuda feature".into())
                }
            }
            _ => Err("backend must be gpu or cpu".into()),
        }
    }

    fn advance(
        &mut self,
        lattice: &mut Lattice,
        sheet: &[SheetFace; SHEET_FACES],
        stage: usize,
    ) -> Result<(), String> {
        match self {
            Self::Cpu => {
                set_sheet_weights(lattice, sheet, Some(stage))?;
                for _ in 0..UPDATE_BLOCK {
                    lattice.update(OVERRELAX);
                }
                set_sheet_weights(lattice, sheet, None)?;
            }
            #[cfg(feature = "cuda")]
            Self::Gpu(stages) => {
                let gpu = &mut stages[stage];
                if gpu.sweep != lattice.sweep {
                    return Err("active CUDA stage has an inconsistent global sweep".into());
                }
                for _ in 0..UPDATE_BLOCK {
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
        before: usize,
        after: usize,
        mode: Mode,
    ) -> Result<(), String> {
        match self {
            Self::Cpu => {
                let _ = (lattice, before, after, mode);
            }
            #[cfg(feature = "cuda")]
            Self::Gpu(stages) => {
                if before != after || mode == Mode::Joint {
                    let target = &mut stages[after];
                    target.upload(&lattice.links)?;
                    target.sweep = lattice.sweep;
                }
            }
        }
        Ok(())
    }
}

fn probabilities(
    increments: &[f64; SHEET_FACES],
    bias_slope: f64,
) -> Result<[f64; STAGES], String> {
    let mut weights = [0.0; STAGES];
    let mut prefix = 0.0;
    for k in 1..STAGES {
        prefix += increments[k - 1];
        weights[k] = prefix + bias_slope * k.min(SHEET_FACES - k) as f64;
    }
    if !weights.iter().all(|x| x.is_finite()) {
        return Err("nonfinite categorical logit".into());
    }
    let largest = weights.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    for value in &mut weights {
        *value = (*value - largest).exp();
    }
    let total: f64 = weights.iter().sum();
    for value in &mut weights {
        *value /= total;
    }
    Ok(weights)
}

fn endpoints(probabilities: &[f64; STAGES]) -> [f64; 2] {
    [probabilities[0], probabilities[SHEET_FACES]]
}

struct Draw {
    after: usize,
    uniform: f64,
    actual_endpoints: [f64; 2],
    comparison: Option<[[f64; 2]; 2]>,
    staples: [Option<[Quaternion; 2]>; SHEET_FACES],
}

fn draw_stage(
    lattice: &Lattice,
    sheet: &[SheetFace; SHEET_FACES],
    epoch: u32,
    color: usize,
    mode: Mode,
    recording: bool,
    bias_slope: f64,
) -> Result<Draw, String> {
    let beta = lattice.beta;
    let mut raw_increments = [0.0; SHEET_FACES];
    let mut joint_increments = [0.0; SHEET_FACES];
    let mut staples = [None; SHEET_FACES];
    let need_joint = mode == Mode::Joint || recording;
    for (j, entry) in sheet.iter().enumerate() {
        let [marked, next, opposite, last] = entry.boundary;
        let u = &lattice.links;
        let detour = u[next].mul(u[opposite].conj()).mul(u[last].conj());
        let raw = -2.0 * beta * u[marked].mul(detour).half_trace();
        raw_increments[j] = raw;
        joint_increments[j] = raw;
        if need_joint && entry.color == color {
            // Every changing face has weight zero on the host at this barrier.
            let base = lattice.staple(entry.site, 0);
            let plus = base.add(detour);
            let minus = base.add(detour.scale(-1.0));
            joint_increments[j] =
                log_q(beta * minus.norm_sq().sqrt())? - log_q(beta * plus.norm_sq().sqrt())?;
            staples[j] = Some([plus, minus]);
        }
    }
    let raw_probabilities = probabilities(&raw_increments, bias_slope)?;
    let joint_probabilities = if need_joint {
        Some(probabilities(&joint_increments, bias_slope)?)
    } else {
        None
    };
    let actual = match mode {
        Mode::Full => &raw_probabilities,
        Mode::Joint => joint_probabilities
            .as_ref()
            .ok_or("joint Gibbs update requires conditional probabilities")?,
    };
    if beta == 0.0 {
        let expected = 1.0 / STAGES as f64;
        if actual.iter().any(|&p| (p - expected).abs() > 2e-15) {
            return Err("beta-zero categorical control is not uniform".into());
        }
    }

    let mut stream = Stream::new(lattice.seed ^ LABEL_XOR, epoch, 0, lattice.replica);
    let uniform = stream.next_f64_open01();
    if !(0.0 < uniform && uniform < 1.0) {
        return Err("label uniform is outside the open unit interval".into());
    }
    let mut cumulative = 0.0;
    let mut after = SHEET_FACES;
    // A draw not matched earlier uses the final cumulative limit of exactly one.
    for (stage, &probability) in actual[..SHEET_FACES].iter().enumerate() {
        cumulative += probability;
        if uniform < cumulative {
            after = stage;
            break;
        }
    }
    let comparison = joint_probabilities
        .as_ref()
        .map(|joint| [endpoints(&raw_probabilities), endpoints(joint)]);
    Ok(Draw {
        after,
        uniform,
        actual_endpoints: endpoints(actual),
        comparison,
        staples,
    })
}

fn refresh_marked(
    lattice: &mut Lattice,
    sheet: &[SheetFace; SHEET_FACES],
    draw: &Draw,
    epoch: u32,
    color: usize,
) -> Result<(), Box<dyn Error>> {
    for (j, entry) in sheet.iter().enumerate() {
        if entry.color != color {
            continue;
        }
        let native_link = entry.boundary[0];
        let staples = draw.staples[j].ok_or("missing marked link conditional staple")?;
        let endpoint = usize::from(j < draw.after);
        let mut stream = Stream::new(
            lattice.seed ^ REFRESH_XOR,
            epoch,
            u32::try_from(native_link)?,
            lattice.replica,
        );
        let refreshed = heat_bath(staples[endpoint], lattice.beta, &mut stream);
        let norm = refreshed.norm_sq().sqrt();
        if !norm.is_finite() || (norm - 1.0).abs() > NORM_TOLERANCE {
            return Err(format!(
                "invalid refreshed quaternion at epoch {epoch}, link {native_link}"
            )
            .into());
        }
        lattice.links[native_link] = refreshed;
    }
    Ok(())
}

fn run() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [cell_arg, mode_arg, replica_arg, backend] = args.as_slice() else {
        return Err("usage: r470-wilson-sheet CELL MODE REPLICA gpu|cpu".into());
    };
    let cell_id: usize = cell_arg.parse()?;
    let Cell {
        beta,
        bias_slope,
        burn,
        frames,
        stride,
    } = *CELLS.get(cell_id).ok_or("CELL must be 0, 1, or 2")?;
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
    if burn % UPDATE_BLOCK != 0 || stride % UPDATE_BLOCK != 0 {
        return Err("burn and stride must be multiples of the barrier interval".into());
    }

    let seed =
        SEED_BASE + 10_000 * cell_id as u64 + 1_000 * u64::from(mode_id) + 100 * u64::from(replica);
    let mut stage = SHEET_FACES * replica as usize / 3;
    let mut lattice = if replica % 2 == 0 {
        Lattice::hot(&SHEET_SHAPE, beta, seed, replica)?
    } else {
        Lattice::cold(&SHEET_SHAPE, beta, seed, replica)?
    };
    lattice.threads = 1;
    let sheet = sheet_faces(&lattice.torus)?;
    let views = [
        color_links(&lattice.torus, &sheet, 0)?,
        color_links(&lattice.torus, &sheet, 1)?,
    ];
    lattice.plaquette_sign = Some(vec![1.0; lattice.torus.plaquette_count()]);
    set_sheet_weights(&mut lattice, &sheet, None)?;
    let mut updates = SheetUpdates::new(backend, &mut lattice, &sheet)?;

    let started = Instant::now();
    let mut ended_burn = started;
    let mut output = BufWriter::new(io::stdout().lock());
    writeln!(
        output,
        "R470 {cell_id} {mode_id} {replica} {seed} {beta:.17e} {burn} {frames} {stride}"
    )?;
    output.flush()?;

    let mut printed = 0;
    let mut refreshes = 0;
    let mut switches = 0;
    let mut endpoint_sums = [[0.0; 2]; 2];
    for update in (UPDATE_BLOCK..=burn + frames * stride).step_by(UPDATE_BLOCK) {
        updates.advance(&mut lattice, &sheet, stage)?;
        let epoch = u32::try_from(update)?;
        if lattice.sweep != u32::try_from(update * (1 + OVERRELAX))? {
            return Err(format!("inconsistent native sweep at epoch {epoch}").into());
        }
        let color = (update / UPDATE_BLOCK) % 2;
        let postburn = update > burn;
        let recording = postburn && (update - burn) % stride == 0;
        let draw = draw_stage(&lattice, &sheet, epoch, color, mode, recording, bias_slope)?;
        if postburn {
            refreshes += 1;
            switches += usize::from(draw.after != stage);
        }
        if recording {
            let [p0, p16] = draw.actual_endpoints;
            let (after, uniform) = (draw.after, draw.uniform);
            write_frame(
                &mut output,
                &lattice,
                &views[color],
                printed,
                format_args!("FRAME {printed} {update} {color} {stage} {after} {uniform:.17e} {p0:.17e} {p16:.17e}"),
            )?;
            output.flush()?;
            printed += 1;
            let pair = draw
                .comparison
                .ok_or("record lacks counterfactual probabilities")?;
            for (sums, means) in endpoint_sums.iter_mut().zip(pair) {
                sums[0] += means[0];
                sums[1] += means[1];
            }
        }
        if mode == Mode::Joint {
            refresh_marked(&mut lattice, &sheet, &draw, epoch, color)?;
        }
        updates.commit_refresh(&lattice, stage, draw.after, mode)?;
        stage = draw.after;
        if update == burn {
            ended_burn = Instant::now();
        }
    }
    if printed != frames || refreshes != frames * stride / UPDATE_BLOCK {
        return Err("incomplete registered frame or refresh schedule".into());
    }
    writeln!(output, "DONE {frames} {refreshes} {switches}")?;
    output.flush()?;
    let n = frames as f64;
    eprintln!(
        "R470 cell={cell_id} mode={mode_id} replica={replica} backend={backend} seconds={:.3} postburn_frame_seconds={:.6} refreshes={refreshes} switches={switches} raw_p0={:.17e} raw_p16={:.17e} joint_p0={:.17e} joint_p16={:.17e}",
        started.elapsed().as_secs_f64(),
        ended_burn.elapsed().as_secs_f64() / n,
        endpoint_sums[0][0] / n,
        endpoint_sums[0][1] / n,
        endpoint_sums[1][0] / n,
        endpoint_sums[1][1] / n,
    );
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("r470-wilson-sheet: {error}");
        std::process::exit(1);
    }
}
