//! Research-only fork measurement for YM-NA1r. See the registered schema in
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-NA1rp/registration.md.
use super::*;

extern "C" {
    fn na1_reset_cubes(h: *mut c_void);
}

const LABELS: [&str; 4] = ["equilibrium_1", "equilibrium_2", "exterior_1", "exterior_2"];

fn replica_base(config: usize, label: usize, cubes: usize) -> u32 {
    u32::try_from(1 + (LABELS.len() * config + label) * cubes).expect("replica identifier overflow")
}

fn reset(e: &Engine) {
    unsafe { na1_reset_cubes(e.h) };
    e.check("identity initialization of cubes");
}

fn pick(out: &[f64], levels: usize, cubes: usize, copy: usize) -> Vec<f64> {
    (0..levels)
        .flat_map(|level| {
            let start = (level * (cubes + 1) + copy) * TESTS;
            out[start..start + TESTS].iter().copied()
        })
        .collect()
}

fn validate_options(a: &Args) -> (Geometry, Run) {
    let allowed = [
        "group", "beta", "n", "window", "side", "configs", "cubes", "therm",
        "separation", "outer-or", "inner", "inner-or", "half-check", "eps",
        "steps", "seed", "real", "device", "out",
    ];
    for key in a.0.keys() {
        assert!(allowed.contains(&key.as_str()), "unknown --{key}");
    }
    let n: usize = a.need("n");
    let w: usize = a.need("window");
    let side: usize = a.need("side");
    assert!([n, w, side].iter().all(|v| *v > 0 && v % 2 == 0),
        "n, W and L must be positive and even");
    assert!(side.checked_pow(4).and_then(|v| v.checked_mul(8)).map_or(false, |v| v <= i32::MAX as usize),
        "geometry exceeds supported indexing range");
    assert!(n <= side && w <= side && w + 2 * n <= side, "L must be at least W+2n");
    let eps: f64 = a.get("eps", 0.25);
    assert!(eps.is_finite() && eps > 0.0, "eps must be positive and finite");
    let mut r = options(a, w);
    r.half_check = a.get("half-check", 0) != 0;
    assert!(!r.half_check, "forks measures full inner length only (--half-check 0)");
    assert!(r.beta.is_finite() && r.beta >= 0.0, "beta must be finite and nonnegative");
    assert!(r.configs > 0 && r.cubes > 0 && r.cubes < i32::MAX as usize);
    assert!(r.separation > 0);
    assert!(r.real_bytes == 4 || r.real_bytes == 8, "--real must be 4 or 8");
    assert!(r.device >= 0);
    assert!(r.seed < u64::MAX, "inner seed would overflow");
    assert!(!r.steps.is_empty() && r.steps.len() <= i32::MAX as usize
        && r.steps[0] >= 0 && r.steps.windows(2).all(|p| p[0] <= p[1]),
        "flow steps must be nonnegative and nondecreasing");
    let fits_counter = |count: Option<usize>| {
        count.map_or(false, |v| v <= u32::MAX as usize)
    };
    assert!(fits_counter(r.configs.checked_mul(LABELS.len()).and_then(|v| v.checked_mul(r.cubes))),
        "fork replica identifier range overflows");
    assert!(fits_counter(r.configs.checked_mul(r.separation)
        .and_then(|v| v.checked_add(r.therm))
        .and_then(|v| v.checked_mul(r.outer_or.checked_add(1)?))),
        "outer sweep counter overflows");
    assert!(fits_counter(r.inner.checked_mul(r.inner_or.checked_add(1).expect("inner-or overflow"))),
        "inner sweep counter overflows");
    (Geometry::new(n, w, side), r)
}

struct ForkRecord {
    config: usize,
    plaquette: f64,
    shift: [i32; 4],
    observed: Vec<f64>,
    corners: Vec<[i64; 4]>,
    density: Vec<f64>,
    // [label][level][copy][test], using the same layout as Engine::measure.
    values: [Vec<f64>; LABELS.len()],
}

fn pipeline_forks(g: &Geometry, r: &Run, mut sink: impl FnMut(ForkRecord)) {
    let e = Engine::new(g, r.cubes, r.real_bytes, r.group, r.device);
    let mut sw = 0u32;
    let mut outer = |updates: usize| {
        for _ in 0..updates {
            for k in 0..=r.outer_or {
                unsafe { na1_sweep_torus(e.h, (k > 0) as i32, r.beta, r.seed, sw) };
                sw += 1;
            }
        }
        e.check("outer sweeps");
    };
    outer(r.therm);
    let proposal = g.proposal();
    for config in 0..r.configs {
        outer(r.separation);
        let plaquette = unsafe { na1_plaquette(e.h) };
        e.check("plaquette");
        let mut s = Stream::new(r.seed, u32::MAX, config as u32, 1);
        let shift = [0; 4].map(|_: i32| ((s.next_u32() as u64 * g.side as u64) >> 32) as i32);
        let corners: Vec<[i64; 4]> = (0..r.cubes).map(|_| g.draw(&proposal, &mut s)).collect();
        let density = corners.iter().map(|&z| g.density(&proposal, z)).collect();
        e.set_cubes(g, &corners);
        e.check("set cubes");

        // The four batches reuse the same copy buffers. Each label starts
        // from the untouched torus, never from an earlier fork.
        let values = std::array::from_fn(|label| {
            unsafe { na1_extract(e.h, shift.as_ptr()) };
            e.check("extract");
            if label >= 2 {
                reset(&e);
            }
            let mut inner = 0;
            e.composites(r.inner, r.inner_or, r.beta, r.seed + 1, &mut inner,
                replica_base(config, label, r.cubes));
            e.check("fork sweeps");
            let out = e.measure(r.eps, &r.steps);
            assert!(out.iter().all(|v| v.is_finite()), "nonfinite measurement");
            out
        });
        let observed = pick(&values[0], r.steps.len(), r.cubes, 0);
        for batch in &values[1..] {
            assert_eq!(observed, pick(batch, r.steps.len(), r.cubes, 0),
                "observed field measurement changed between labels");
        }
        assert!(plaquette.is_finite(), "nonfinite plaquette");
        sink(ForkRecord { config, plaquette, shift, observed, corners, density, values });
    }
}

pub(super) fn cmd_forks(a: &Args) {
    let (g, r) = validate_options(a);
    let path: String = a.need("out");
    assert!(!std::path::Path::new(&path).exists(), "{path} exists; refusing to overwrite");
    let part = format!("{path}.part");
    let mut f = std::io::BufWriter::new(std::fs::OpenOptions::new()
        .write(true).create_new(true).open(&part).expect("cannot create new partial output"));
    let steps = r.steps.iter().map(|v| v.to_string()).collect::<Vec<_>>().join(",");
    let header = format!(
        "# YM-NA1r forks v1\n# group {} beta {} n {} window {} side {}\n# configs {} cubes {} therm {} separation {} outer_or {}\n# inner {} inner_or {} eps {} steps {} tests {}\n# seed {} inner_seed {} real_bytes {} gpu {}\n# device {}\n# columns: O config observed plaquette shift0 shift1 shift2 shift3 X... | Z config cube_id z0 z1 z2 z3 q weight label replica X...\n",
        if r.group == 2 { "su2" } else { "u1" },
        r.beta, g.n, g.w, g.side, r.configs, r.cubes, r.therm, r.separation, r.outer_or,
        r.inner, r.inner_or, r.eps, steps, TESTS, r.seed, r.seed + 1, r.real_bytes,
        unsafe { na1_is_gpu() }, r.device,
    );
    f.write_all(header.as_bytes()).unwrap();
    eprint!("{header}");
    let text = |x: &[f64]| x.iter().map(|v| format!(" {v:.17e}")).collect::<String>();
    let start = Instant::now();
    pipeline_forks(&g, &r, |rec| {
        let i = rec.config;
        let [s0, s1, s2, s3] = rec.shift;
        writeln!(f, "O {i} observed {:.17e} {s0} {s1} {s2} {s3}{}",
            rec.plaquette, text(&rec.observed)).unwrap();
        for (j, &[z0, z1, z2, z3]) in rec.corners.iter().enumerate() {
            let q = rec.density[j];
            let weight = 1.0 / ((g.n as f64).powi(4) * q);
            assert!(q > 0.0 && q.is_finite() && weight.is_finite());
            for (label, tag) in LABELS.iter().enumerate() {
                let replica = replica_base(i, label, r.cubes) + j as u32;
                let x = pick(&rec.values[label], r.steps.len(), r.cubes, j + 1);
                writeln!(f, "Z {i} {j} {z0} {z1} {z2} {z3} {q:.17e} {weight:.17e} {tag} {replica}{}",
                    text(&x)).unwrap();
            }
        }
        if (i + 1) % 50 == 0 || i + 1 == r.configs {
            eprintln!("config {} of {}, {:.1} s", i + 1, r.configs, start.elapsed().as_secs_f64());
        }
    });
    writeln!(f, "# END").unwrap();
    f.flush().unwrap();
    drop(f);
    // Publish atomically without overwriting a concurrent writer's final file.
    std::fs::hard_link(&part, &path).expect("cannot publish completed fork output");
    std::fs::remove_file(&part).unwrap();
    println!("wrote {path} in {:.1} s", start.elapsed().as_secs_f64());
}

fn in_cube(g: &Geometry, z: [i64; 4], link: usize) -> bool {
    let x = coordinates(link / 4, g.box_side).map(|v| v as i64 - g.n as i64);
    (0..4).all(|m| x[m] >= z[m] && x[m] < z[m] + g.n as i64)
}

fn check_frozen(g: &Geometry, e: &Engine, corners: &[[i64; 4]], before: &[f64], after: &[f64]) {
    for c in 0..=e.cubes {
        for l in 0..e.box_links {
            if c == 0 || !in_cube(g, corners[c - 1], l) {
                let k = 4 * (c * e.box_links + l);
                assert_eq!(before[k..k + 4], after[k..k + 4], "exterior or observed link changed");
            }
        }
    }
}

pub(super) fn cmd_validate_forks(a: &Args) {
    let device = a.get("device", 0);
    let g = Geometry::new(2, 6, 10);
    let corners = [[-1, -1, -1, -1], [5, 5, 5, 5], [1, 2, -1, 4]];
    let steps = [0, 2, 5];
    let shift = [3, 1, 4, 2];
    for group in [2, 1] {
        for bytes in [8, 4] {
            let e = Engine::new(&g, corners.len(), bytes, group, device);
            let u = random_links(e.torus_links, group, 5);
            unsafe { na1_set_torus(e.h, u.as_ptr()) };
            let torus = e.torus();
            unsafe { na1_extract(e.h, shift.as_ptr()) };
            e.set_cubes(&g, &corners);
            let original = e.copies();
            let observed = e.measure(0.25, &steps);
            let x0 = pick(&observed, steps.len(), e.cubes, 0);
            for c in 1..=e.cubes {
                assert_eq!(pick(&observed, steps.len(), e.cubes, c), x0);
            }
            assert_eq!(original, e.copies(), "flow mutated extracted links");

            reset(&e);
            let identity = e.copies();
            check_frozen(&g, &e, &corners, &original, &identity);
            let mut changed = original.clone();
            for (j, &z) in corners.iter().enumerate() {
                let mut reset_count = 0;
                for l in 0..e.box_links {
                    if in_cube(&g, z, l) {
                        let k = 4 * ((j + 1) * e.box_links + l);
                        assert_eq!(identity[k..k + 4], [1., 0., 0., 0.]);
                        // Negation is a different valid group element in both groups.
                        for v in &mut changed[k..k + 4] { *v = -*v; }
                        reset_count += 1;
                    }
                }
                assert_eq!(reset_count, 4 * g.n.pow(4));
            }

            // Same seed and replica deliberately used only in this fixture:
            // varying every original interior link must have no effect once reset.
            let update = |seed, replica| {
                let mut sweep = 0;
                e.composites(2, 1, 2.0, seed, &mut sweep, replica);
                let links = e.copies();
                check_frozen(&g, &e, &corners, &original, &links);
                let measured = e.measure(0.25, &steps);
                assert_eq!(pick(&measured, steps.len(), e.cubes, 0), x0);
                assert_eq!(e.torus(), torus);
                assert_eq!(e.copies(), links);
                (links, measured)
            };
            let first = update(9, replica_base(0, 2, e.cubes));
            unsafe { na1_set_box(e.h, changed.as_ptr()) };
            reset(&e);
            assert_eq!(identity, e.copies());
            let replay = update(9, replica_base(0, 2, e.cubes));
            assert_eq!(first, replay, "predictor depends on original interior");
            unsafe { na1_extract(e.h, shift.as_ptr()) };
            reset(&e);
            assert_eq!(identity, e.copies());
            let second = update(9, replica_base(0, 3, e.cubes));
            for c in 1..=e.cubes {
                let k = 4 * c * e.box_links;
                let end = k + 4 * e.box_links;
                assert_ne!(first.0[k..end], second.0[k..end], "exterior forks identical");
            }

            // The equilibrium forks both start from the observed field.
            unsafe { na1_extract(e.h, shift.as_ptr()) };
            assert_eq!(e.copies(), original);
            let f1 = update(9, replica_base(0, 0, e.cubes));
            unsafe { na1_extract(e.h, shift.as_ptr()) };
            assert_eq!(e.copies(), original);
            let f2 = update(9, replica_base(0, 1, e.cubes));
            for c in 1..=e.cubes {
                let k = 4 * c * e.box_links;
                let end = k + 4 * e.box_links;
                assert_ne!(f1.0[k..end], f2.0[k..end], "equilibrium forks identical");
            }
            unsafe { na1_extract(e.h, shift.as_ptr()) };
            assert_eq!(e.copies(), original);
            println!("PASS fork isolation, full cube reset, replay and distinct streams: group {group}, real {bytes}");
        }
    }
}
