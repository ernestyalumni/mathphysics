use std::fs::{File, OpenOptions};
use std::path::Path;

const BETAS: [f64; 8] = [1.75, 1.85, 1.95, 2.05, 2.15, 2.25, 2.32, 2.3898];
const SWAP_SEED_BASE: u64 = 9_492_000_000;
const RUNG_SEED_BASE: u64 = 9_492_100_000;
const EXCHANGE_PERIOD: usize = 16;
const BURN: usize = 1024;
const POSTBURN_BARRIERS: usize = 1024;
const BURN_BARRIERS: usize = BURN / EXCHANGE_PERIOD;
const AUDIT_PERIOD: usize = 16;
const HIGH_PERIOD: usize = 4;
const LINKS_PER_FIELD: usize = 1024;
const FIELD_BYTES: usize = LINKS_PER_FIELD * 4 * std::mem::size_of::<f64>();
const AUDIT_FIELDS: usize = (POSTBURN_BARRIERS / AUDIT_PERIOD) * (4 + 3) * 2;
const AUDIT_NORM_TOLERANCE: f64 = 1e-10;

struct Rung {
    lattice: Lattice,
    updates: SheetUpdates,
    stage: usize,
    origin: usize,
}

impl Rung {
    fn new(
        chain: u32,
        slot: usize,
        backend: &str,
        sheet: &[SheetFace; SHEET_FACES],
    ) -> Result<Self, Box<dyn Error>> {
        let beta = BETAS[slot];
        let seed = RUNG_SEED_BASE + 10_000 * u64::from(chain) + 100 * slot as u64;
        let replica = u32::try_from(BETAS.len())? * chain + u32::try_from(slot)?;
        let hot = (chain as usize + slot) % 2 == 0;
        let mut lattice = if hot {
            Lattice::hot(&SHEET_SHAPE, beta, seed, replica)?
        } else {
            Lattice::cold(&SHEET_SHAPE, beta, seed, replica)?
        };
        lattice.threads = 1;
        lattice.plaquette_sign = Some(vec![1.0; lattice.torus.plaquette_count()]);
        set_sheet_weights(&mut lattice, sheet, None)?;
        let updates = SheetUpdates::new(backend, &mut lattice, sheet)?;
        let stage = if hot { 0 } else { SHEET_FACES };
        Ok(Self {
            lattice,
            updates,
            stage,
            origin: slot,
        })
    }

    fn advance(
        &mut self,
        sheet: &[SheetFace; SHEET_FACES],
        bias: &[f64; STAGES],
        update: usize,
    ) -> Result<(), Box<dyn Error>> {
        self.updates.advance(&mut self.lattice, sheet, self.stage)?;
        let epoch = u32::try_from(update)?;
        if self.lattice.sweep != u32::try_from(update * (1 + OVERRELAX))? {
            return Err(format!("inconsistent native rung sweep at epoch {epoch}").into());
        }
        let color = (update / UPDATE_BLOCK) % 2;
        let posterior = stage_posteriors(&self.lattice, sheet, color, bias)?;
        let draw = joint_draw(&self.lattice, epoch, posterior)?;
        refresh_marked(&mut self.lattice, sheet, &draw, epoch, color)?;
        self.stage = draw.after;
        self.updates.install_field(&self.lattice, self.stage)?;
        Ok(())
    }
}

struct EnergyFace {
    links: [usize; 4],
    rank: usize,
}

fn energy_faces(torus: &Torus, sheet: &[SheetFace; SHEET_FACES]) -> Vec<EnergyFace> {
    let mut ranks = vec![SHEET_FACES; torus.plaquette_count()];
    for (j, face) in sheet.iter().enumerate() {
        ranks[face.face] = j;
    }
    let mut faces = Vec::with_capacity(ranks.len());
    for site in 0..torus.site_count() {
        for plane in 0..torus.plane_count() {
            let (a, b) = torus.plane_directions(plane);
            let face = torus.plaquette_index(site, a, b);
            faces.push(EnergyFace {
                links: torus.plaquette_links(site, a, b),
                rank: ranks[face],
            });
        }
    }
    faces
}

fn signed_energy(slot: &Rung, faces: &[EnergyFace]) -> Result<f64, String> {
    let links = &slot.lattice.links;
    let mut sum = 0.0;
    let mut correction = 0.0;
    for face in faces {
        let [a, b, c, d] = face.links;
        let trace = links[a]
            .mul(links[b])
            .mul(links[c].conj())
            .mul(links[d].conj())
            .half_trace();
        let contribution = if face.rank < slot.stage {
            -trace
        } else {
            trace
        };
        let adjusted = contribution - correction;
        let next = sum + adjusted;
        correction = (next - sum) - adjusted;
        sum = next;
    }
    if !sum.is_finite() {
        return Err("nonfinite signed Wilson plaquette sum".into());
    }
    Ok(sum)
}

struct Audit {
    output: BufWriter<File>,
    bytes: Box<[u8; FIELD_BYTES]>,
    frames: usize,
}

impl Audit {
    fn new(path: &Path) -> io::Result<Self> {
        let file = OpenOptions::new().write(true).create_new(true).open(path)?;
        Ok(Self {
            output: BufWriter::new(file),
            bytes: Box::new([0; FIELD_BYTES]),
            frames: 0,
        })
    }

    fn write(
        &mut self,
        ledger: &mut impl Write,
        links: &[Quaternion],
        chain: u32,
        barrier: usize,
        rung: usize,
        slot: usize,
    ) -> Result<(), Box<dyn Error>> {
        if links.len() != LINKS_PER_FIELD {
            return Err("audit field has the wrong number of native links".into());
        }
        for (link, bytes) in links.iter().zip(self.bytes.chunks_exact_mut(32)) {
            let norm = link.norm_sq();
            if !norm.is_finite() || (norm - 1.0).abs() > AUDIT_NORM_TOLERANCE {
                return Err(
                    format!("nonunit audit quaternion at barrier {barrier}, rung {rung}").into(),
                );
            }
            for (component, part) in link.a.into_iter().zip(bytes.chunks_exact_mut(8)) {
                part.copy_from_slice(&component.to_le_bytes());
            }
        }
        // Record ordinal in this ledger is the binary offset divided by FIELD_BYTES.
        writeln!(ledger, "AUDIT {chain} {barrier} {rung} {slot}")?;
        self.output.write_all(&self.bytes[..])?;
        self.frames += 1;
        Ok(())
    }
}

struct Exchange {
    chain: u32,
    barrier: usize,
    update: usize,
}

fn propose(
    chain_slots: &mut [Rung],
    lower: usize,
    faces: &[EnergyFace],
    exchange: &Exchange,
    ledger: &mut impl Write,
    audit: Option<&mut Audit>,
) -> Result<bool, Box<dyn Error>> {
    let (left, right) = chain_slots.split_at_mut(lower + 1);
    let low = &mut left[lower];
    let high = &mut right[0];
    let low_energy = signed_energy(low, faces)?;
    let high_energy = signed_energy(high, faces)?;
    let log_ratio = (high.lattice.beta - low.lattice.beta) * (low_energy - high_energy);
    let Exchange {
        chain,
        barrier,
        update,
    } = *exchange;
    let mut rng = Stream::new(
        SWAP_SEED_BASE + u64::from(chain),
        u32::try_from(update)?,
        u32::try_from(lower)?,
        chain,
    );
    let uniform = rng.next_f64_open01();
    if !log_ratio.is_finite() || !(0.0 < uniform && uniform < 1.0) {
        return Err("invalid swap log ratio or open-interval uniform".into());
    }
    let accept = uniform.ln() < log_ratio.min(0.0);
    writeln!(
        ledger,
        "SWAP {chain} {barrier} {update} {lower} {} {} {} {} {low_energy:.17e} {high_energy:.17e} {log_ratio:.17e} {uniform:.17e} {}",
        low.stage, high.stage, low.origin, high.origin, u8::from(accept)
    )?;
    if let Some(audit) = audit {
        audit.write(ledger, &low.lattice.links, chain, barrier, lower, 0)?;
        audit.write(ledger, &high.lattice.links, chain, barrier, lower, 1)?;
    }
    if accept {
        std::mem::swap(&mut low.lattice.links, &mut high.lattice.links);
        std::mem::swap(&mut low.stage, &mut high.stage);
        std::mem::swap(&mut low.origin, &mut high.origin);
        low.updates.install_field(&low.lattice, low.stage)?;
        high.updates.install_field(&high.lattice, high.stage)?;
    }
    Ok(accept)
}

fn validate_origins(rungs: &[Rung]) -> Result<(), String> {
    let mut seen = [false; BETAS.len()];
    for rung in rungs {
        if rung.origin >= seen.len() || seen[rung.origin] {
            return Err("exchange origin tags are not a permutation".into());
        }
        seen[rung.origin] = true;
    }
    Ok(())
}

fn run() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let (chain_arg, backend, audit_path) = match args.as_slice() {
        [chain, backend] => (chain, backend, None),
        [chain, backend, path] => (chain, backend, Some(path.as_str())),
        _ => return Err("usage: r492 CHAIN gpu|cpu [AUDIT_BIN]".into()),
    };
    let chain: u32 = chain_arg.parse()?;
    if chain > 3 || (backend != "cpu" && backend != "gpu") {
        return Err("registered selectors are CHAIN 0 through 3 and backend gpu or cpu".into());
    }

    let torus = Torus::new(&SHEET_SHAPE).ok_or("invalid registered torus")?;
    let sheet = sheet_faces(&torus)?;
    for color in 0..2 {
        for link in color_links(&torus, &sheet, color)? {
            let [x0, x1, x2, x3, direction] = link.key;
            let site = torus.site_index(&[x0, x1, x2, x3]);
            if link.native != torus.link_index(site, direction) {
                return Err("registered color link disagrees with native binary ordering".into());
            }
        }
    }
    let faces = energy_faces(&torus, &sheet);
    let bias = FROZEN_BIAS_CENTS.map(|cents| f64::from(cents) / 100.0);
    let mut rungs = Vec::with_capacity(BETAS.len());
    for slot in 0..BETAS.len() {
        rungs.push(Rung::new(chain, slot, backend, &sheet)?);
    }
    let default_audit_path = format!("r492-audit-{chain}.bin");
    let mut audit = Audit::new(Path::new(audit_path.unwrap_or(&default_audit_path)))?;
    let mut ledger = BufWriter::new(io::stdout().lock());
    let started = Instant::now();
    let mut accepted = 0;
    let mut attempts = 0;
    let mut high_rows = 0;
    for barrier in 0..BURN_BARRIERS + POSTBURN_BARRIERS {
        let update = (barrier + 1) * EXCHANGE_PERIOD;
        for epoch in (update - EXCHANGE_PERIOD + UPDATE_BLOCK..=update).step_by(UPDATE_BLOCK) {
            for rung in &mut rungs {
                rung.advance(&sheet, &bias, epoch)?;
            }
        }

        let postburn = update.saturating_sub(BURN) / EXCHANGE_PERIOD;
        let position = postburn % AUDIT_PERIOD;
        let audited = postburn != 0 && (position == 0 || position + 1 == AUDIT_PERIOD);
        let exchange = Exchange {
            chain,
            barrier,
            update,
        };
        for lower in (barrier % 2..BETAS.len() - 1).step_by(2) {
            let audited_fields = if audited { Some(&mut audit) } else { None };
            let swapped = propose(
                &mut rungs,
                lower,
                &faces,
                &exchange,
                &mut ledger,
                audited_fields,
            )?;
            attempts += 1;
            accepted += usize::from(swapped);
        }
        validate_origins(&rungs)?;
        if postburn != 0 && postburn % HIGH_PERIOD == 0 {
            let high = &rungs[BETAS.len() - 1];
            let posterior = stage_posteriors(&high.lattice, &sheet, 0, &bias)?;
            let [raw0, raw16] = endpoints(&posterior.raw);
            let [joint0, joint16] = endpoints(&posterior.joint);
            writeln!(
                ledger,
                "HIGH {chain} {barrier} {update} {} {raw0:.17e} {raw16:.17e} {joint0:.17e} {joint16:.17e}",
                high.stage
            )?;
            high_rows += 1;
        }
        ledger.flush()?;
    }

    let barriers = BURN_BARRIERS + POSTBURN_BARRIERS;
    if attempts != (barriers / 2) * 7
        || audit.frames != AUDIT_FIELDS
        || high_rows != POSTBURN_BARRIERS / HIGH_PERIOD
    {
        return Err("incomplete registered exchange, audit, or high-rung record schedule".into());
    }
    audit.output.flush()?;
    ledger.flush()?;
    eprintln!(
        "R492 chain={chain} backend={backend} seconds={:.3} attempts={attempts} accepted={accepted} audit_fields={} high_rows={high_rows} bias_correction_cents={}",
        started.elapsed().as_secs_f64(),
        audit.frames,
        FROZEN_BIAS_CENTS[0] - FROZEN_BIAS_CENTS[SHEET_FACES]
    );
    Ok(())
}

fn main() {
    if let Err(error) = run() {
        eprintln!("r492: {error}");
        std::process::exit(1);
    }
}
