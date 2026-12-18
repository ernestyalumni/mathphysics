//! Correlators of the 0++ plaquette operator and of the torelon at every lattice momentum, binned.
//! Usage: dispersion_scan <L> <T> <beta> <therm> <meas> <every> <seed> <bin> <out-prefix> [gpu|cpu] [epp]
//!
//! With the optional last argument `epp` (YM-N25) the program also measures the E++ plaquette operator at zero
//! momentum (below); without it the output is unchanged.
//!
//! Lattice L^3 x T, time = direction 3, the same updates, measurement schedule and smearing (0, 4, 8, 16 APE steps,
//! alpha 0.5, spatial links only) as `torelon_scan`, so the same seed gives the same configurations.
//!
//! Operators, for smearing level i, time slice t and momentum p = 2 pi k / L:
//!   glueball: o_i(k, t) = L^-3 sum_x exp(-i p.x) a_i(x, t), k in {0..L-1}^3, where a_i(x, t) is the mean of a0 over
//!             the three spatial plaquettes based at (x, t);
//!   torelon:  o_i(j; q, t) = L^-2 sum_y exp(-i q.y) P_i(j; y, t), q in {0..L-1}^2, where P is a0 of the Polyakov loop
//!             winding once around the spatial direction j and y runs over the two transverse coordinates.
//! Per measurement, for i <= j and t = 0..T/2,
//!   A_ij(k, t) = (1/2T) sum_t0 Re[ o_i(k, t0) conj o_j(k, t0+t) + o_j(k, t0) conj o_i(k, t0+t) ],
//! averaged over the momenta of a class: all k with the same sorted tuple of min(k_a, L - k_a) (the orbit of k under
//! permutations and reflections of the axes). The torelon is also averaged over its three directions. At k = 0 the
//! glueball A_ij is the quantity that `glueball_fit` forms from a `torelon_scan` plaquette stream.
//!
//! Output <out-prefix>-disp.tsv. Header lines start with `#` and list the classes with their multiplicities. Every
//! <bin> measurements one block is written and flushed; each line of a block is
//!   G <bin index> <class> <measurements> <sums of A_ij(t), i <= j, t = 0..T/2>      (glueball)
//!   P <bin index> <class> <measurements> <the same for the torelon>
//!   E <bin index> 0 <measurements> <the same for the E++ operator at rest>           (only with `epp`)
//!   GB <bin index> 0 <measurements> <sums of (1/T) sum_t o_i(0, t), i = 0..3>      (for the vacuum subtraction)
//! Sums are over the measurements of the bin. A partial last bin is not written. GB is the last line of a block.
//!
//! E++ (with `epp`): with s_ab(t) = L^-3 sum_x a0 of the plaquette in the spatial plane (a, b) at (x, t), the two
//! components e_1 = (s_01 - s_02)/sqrt 2 and e_2 = (s_01 + s_02 - 2 s_12)/sqrt 6 span the two-dimensional E
//! representation of the cubic group; A_ij(t) is the mean over the two components, and the header has the line
//! `# E 0 2` (class 0, two states). Its expectation vanishes by cubic symmetry, so no vacuum term is written.
use lattice_gauge::glueball::ape_step;
use lattice_gauge::su2::Quaternion;
use lattice_gauge::torus::Torus;
use lattice_gauge::wilson::Lattice;
use std::io::Write;
use std::time::Instant;

const STEPS: [usize; 4] = [0, 4, 8, 16];
const LEVELS: usize = 4;
type Cx = (f64, f64);

/// a(x, t): mean of a0 over the three spatial plaquettes based at the site; entry [t][x0 + L (x1 + L x2)].
/// If `planes` is given, planes[t][o] also receives the sum over the slice of a0 of the plaquettes in the plane
/// o = (0,1), (0,2), (1,2).
fn plaquette_field(torus: &Torus, links: &[Quaternion], l: usize, nt: usize, mut planes: Option<&mut Vec<[f64; 3]>>) -> Vec<Vec<Cx>> {
    let mut out = vec![vec![(0.0, 0.0); l * l * l]; nt];
    let link = |s: usize, m: usize| links[torus.link_index(s, m)];
    for site in 0..torus.site_count() {
        let x = torus.site_coordinates(site);
        let mut sum = 0.0;
        let mut o = 0;
        for mu in 0..3 {
            let x_mu = torus.neighbor(site, mu, true);
            for nu in mu + 1..3 {
                let x_nu = torus.neighbor(site, nu, true);
                let p = link(site, mu).mul(link(x_mu, nu)).mul(link(x_nu, mu).conj()).mul(link(site, nu).conj()).half_trace();
                sum += p;
                if let Some(acc) = planes.as_deref_mut() {
                    acc[x[3]][o] += p;
                }
                o += 1;
            }
        }
        out[x[3]][x[0] + l * (x[1] + l * x[2])].0 = sum / 3.0;
    }
    out
}

/// The two E++ components (e_1, e_2) of every slice from the plane sums, normalized by `norm` = L^-3; entry [t][c].
fn epp_components(planes: &[[f64; 3]], norm: f64) -> Vec<Vec<Cx>> {
    planes
        .iter()
        .map(|s| {
            let e1 = (s[0] - s[1]) / std::f64::consts::SQRT_2;
            let e2 = (s[0] + s[1] - 2.0 * s[2]) / 6f64.sqrt();
            vec![(e1 * norm, 0.0), (e2 * norm, 0.0)]
        })
        .collect()
}

/// P(j; y, t): a0 of the loop winding once around direction j; entry [j][t][u + L v], (u, v) the other two spatial
/// coordinates in increasing order of direction.
fn polyakov_field(torus: &Torus, links: &[Quaternion], l: usize, nt: usize) -> Vec<Vec<Vec<Cx>>> {
    let mut out = vec![vec![vec![(0.0, 0.0); l * l]; nt]; 3];
    for site in 0..torus.site_count() {
        let x = torus.site_coordinates(site);
        for j in 0..3 {
            if x[j] != 0 {
                continue;
            }
            let mut p = Quaternion::IDENTITY;
            let mut s = site;
            for _ in 0..l {
                p = p.mul(links[torus.link_index(s, j)]);
                s = torus.neighbor(s, j, true);
            }
            let (u, v) = match j {
                0 => (x[1], x[2]),
                1 => (x[0], x[2]),
                _ => (x[0], x[1]),
            };
            out[j][x[3]][u + l * v].0 = p.half_trace();
        }
    }
    out
}

/// In place: data[k] = sum_x exp(-2 pi i k.x / L) data[x] on an array of side L in `dims` dimensions.
fn dft(data: &mut [Cx], l: usize, dims: usize, twiddle: &[Cx]) {
    let n = data.len();
    let mut line = vec![(0.0, 0.0); l];
    let mut stride = 1;
    for _ in 0..dims {
        for base in 0..n {
            if (base / stride) % l != 0 {
                continue;
            }
            for (k, out) in line.iter_mut().enumerate() {
                let (mut re, mut im) = (0.0, 0.0);
                for x in 0..l {
                    let (c, s) = twiddle[(k * x) % l];
                    let (a, b) = data[base + x * stride];
                    re += a * c - b * s;
                    im += a * s + b * c;
                }
                *out = (re, im);
            }
            for k in 0..l {
                data[base + k * stride] = line[k];
            }
        }
        stride *= l;
    }
}

/// Classes of momenta in `dims` dimensions: (class of each k, sorted folded tuple of each class, multiplicity).
fn classes(l: usize, dims: usize) -> (Vec<usize>, Vec<Vec<usize>>, Vec<usize>) {
    let n = l.pow(dims as u32);
    let mut keys: Vec<Vec<usize>> = Vec::new();
    let mut class_of = vec![0usize; n];
    let mut mult: Vec<usize> = Vec::new();
    for k in 0..n {
        let mut key: Vec<usize> = (0..dims).map(|a| (k / l.pow(a as u32)) % l).map(|c| c.min(l - c)).collect();
        key.sort_unstable();
        let c = match keys.iter().position(|x| *x == key) {
            Some(c) => c,
            None => {
                keys.push(key);
                mult.push(0);
                keys.len() - 1
            }
        };
        class_of[k] = c;
        mult[c] += 1;
    }
    (class_of, keys, mult)
}

/// Adds weight[class] * A_ij(k, t) of every momentum k to acc[class][pair, t]; o is [level][t][k].
fn accumulate(o: &[Vec<Vec<Cx>>], class_of: &[usize], weight: &[f64], nt: usize, tmax: usize, acc: &mut [Vec<f64>]) {
    for (k, &c) in class_of.iter().enumerate() {
        let w = weight[c] / (2.0 * nt as f64);
        let mut p = 0;
        for i in 0..LEVELS {
            for j in i..LEVELS {
                for t in 0..=tmax {
                    let mut s = 0.0;
                    for t0 in 0..nt {
                        let t1 = (t0 + t) % nt;
                        let (a, b) = o[i][t0][k];
                        let (c2, d) = o[j][t1][k];
                        let (e, f) = o[j][t0][k];
                        let (g, h) = o[i][t1][k];
                        s += a * c2 + b * d + e * g + f * h;
                    }
                    acc[c][p] += w * s;
                    p += 1;
                }
            }
        }
    }
}

fn write_line(f: &mut impl Write, kind: &str, bin: usize, class: usize, n: usize, v: &[f64]) {
    writeln!(f, "{kind}\t{bin}\t{class}\t{n}\t{}", v.iter().map(|x| format!("{x:.10e}")).collect::<Vec<_>>().join("\t")).unwrap();
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 10 || a[10..].iter().any(|s| !["gpu", "cpu", "epp"].contains(&s.as_str())) {
        eprintln!("usage: dispersion_scan <L> <T> <beta> <therm> <meas> <every> <seed> <bin> <out-prefix> [gpu|cpu] [epp]");
        std::process::exit(2);
    }
    let (l, nt): (usize, usize) = (a[1].parse().unwrap(), a[2].parse().unwrap());
    let beta: f64 = a[3].parse().unwrap();
    let (therm, meas, every): (usize, usize, usize) = (a[4].parse().unwrap(), a[5].parse().unwrap(), a[6].parse().unwrap());
    let seed: u64 = a[7].parse().unwrap();
    let bin: usize = a[8].parse().unwrap();
    let use_gpu = a[10..].iter().any(|s| s == "gpu");
    let epp = a[10..].iter().any(|s| s == "epp");
    let tmax = nt / 2;
    let mut lattice = Lattice::hot(&[l, l, l, nt], beta, seed, 0).unwrap();
    #[cfg(feature = "cuda")]
    let mut gpu = if use_gpu { Some(lattice_gauge::cuda::GpuLattice::from_cpu(&lattice).unwrap()) } else { None };
    #[cfg(not(feature = "cuda"))]
    if use_gpu {
        eprintln!("built without the cuda feature");
        std::process::exit(2);
    }
    let twiddle: Vec<Cx> = (0..l).map(|m| {
        let x = 2.0 * std::f64::consts::PI * m as f64 / l as f64;
        (x.cos(), -x.sin())
    }).collect();
    let (g_class, g_keys, g_mult) = classes(l, 3);
    let (p_class, p_keys, p_mult) = classes(l, 2);
    assert!(g_mult.iter().sum::<usize>() == l * l * l && p_mult.iter().sum::<usize>() == l * l);
    let g_weight: Vec<f64> = g_mult.iter().map(|&m| 1.0 / m as f64).collect();
    let p_weight: Vec<f64> = p_mult.iter().map(|&m| 1.0 / (3.0 * m as f64)).collect();
    let width = LEVELS * (LEVELS + 1) / 2 * (tmax + 1);
    let mut f = std::io::BufWriter::new(std::fs::File::create(format!("{}-disp.tsv", a[9])).unwrap());
    writeln!(f, "# dispersion_scan L={l} T={nt} beta={beta} therm={therm} meas={meas} every={every} seed={seed} bin={bin} tmax={tmax} levels=0,4,8,16").unwrap();
    for (c, key) in g_keys.iter().enumerate() {
        writeln!(f, "# G {c} {} {} {} {}", key[0], key[1], key[2], g_mult[c]).unwrap();
    }
    for (c, key) in p_keys.iter().enumerate() {
        writeln!(f, "# P {c} {} {} {}", key[0], key[1], p_mult[c]).unwrap();
    }
    if epp {
        writeln!(f, "# E 0 2").unwrap();
    }
    f.flush().unwrap();
    let mut g_acc = vec![vec![0.0; width]; g_keys.len()];
    let mut p_acc = vec![vec![0.0; width]; p_keys.len()];
    let mut e_acc = vec![vec![0.0; width]; 1];
    let mut b_acc = vec![0.0; LEVELS];
    let (mut in_bin, mut bins_written) = (0usize, 0usize);
    let (g_norm, p_norm) = (1.0 / (l * l * l) as f64, 1.0 / (l * l) as f64);
    let t0 = Instant::now();
    for m in 0..therm + meas * every {
        #[cfg(feature = "cuda")]
        if let Some(g) = gpu.as_mut() {
            g.update(2).unwrap();
        } else {
            lattice.update(2);
        }
        #[cfg(not(feature = "cuda"))]
        lattice.update(2);
        if m < therm || (m - therm) % every != every - 1 {
            continue;
        }
        let k = (m - therm) / every;
        #[cfg(feature = "cuda")]
        if let Some(g) = gpu.as_mut() {
            lattice.links = g.download().unwrap();
            if k % 50 == 49 {
                lattice.reunitarize();
                g.upload(&lattice.links).unwrap();
            }
        } else if k % 50 == 49 {
            lattice.reunitarize();
        }
        #[cfg(not(feature = "cuda"))]
        if k % 50 == 49 {
            lattice.reunitarize();
        }
        let mut links = lattice.links.clone();
        let mut done = 0;
        let mut glue: Vec<Vec<Vec<Cx>>> = Vec::with_capacity(LEVELS);
        let mut tor: Vec<Vec<Vec<Vec<Cx>>>> = vec![Vec::with_capacity(LEVELS); 3];
        let mut epp_levels: Vec<Vec<Vec<Cx>>> = Vec::with_capacity(LEVELS);
        for &steps in STEPS.iter() {
            while done < steps {
                links = ape_step(&lattice.torus, &links, 3, 0.5);
                done += 1;
            }
            let mut planes = vec![[0.0; 3]; nt];
            let mut field = plaquette_field(&lattice.torus, &links, l, nt, if epp { Some(&mut planes) } else { None });
            if epp {
                epp_levels.push(epp_components(&planes, g_norm));
            }
            let parseval: f64 = field[0].iter().map(|z| z.0 * z.0).sum();
            for (t, slice) in field.iter_mut().enumerate() {
                dft(slice, l, 3, &twiddle);
                if k == 0 && t == 0 {
                    // sum_k |o(k)|^2 = L^3 sum_x a(x)^2 for the unnormalized transform
                    let q: f64 = slice.iter().map(|z| z.0 * z.0 + z.1 * z.1).sum();
                    assert!((q - parseval * (l * l * l) as f64).abs() <= 1e-9 * q, "Fourier transform fails Parseval");
                }
                for z in slice.iter_mut() {
                    *z = (z.0 * g_norm, z.1 * g_norm);
                }
            }
            glue.push(field);
            let loops = polyakov_field(&lattice.torus, &links, l, nt);
            for (j, mut dir) in loops.into_iter().enumerate() {
                for slice in dir.iter_mut() {
                    dft(slice, l, 2, &twiddle);
                    for z in slice.iter_mut() {
                        *z = (z.0 * p_norm, z.1 * p_norm);
                    }
                }
                tor[j].push(dir);
            }
        }
        accumulate(&glue, &g_class, &g_weight, nt, tmax, &mut g_acc);
        for dir in tor.iter() {
            accumulate(dir, &p_class, &p_weight, nt, tmax, &mut p_acc);
        }
        if epp {
            // the two components play the role of two momenta of one class, each with weight 1/2
            accumulate(&epp_levels, &[0, 0], &[0.5], nt, tmax, &mut e_acc);
        }
        for i in 0..LEVELS {
            b_acc[i] += (0..nt).map(|t| glue[i][t][0].0).sum::<f64>() / nt as f64;
        }
        in_bin += 1;
        if in_bin == bin {
            for (c, v) in g_acc.iter_mut().enumerate() {
                write_line(&mut f, "G", bins_written, c, in_bin, v);
                v.iter_mut().for_each(|x| *x = 0.0);
            }
            for (c, v) in p_acc.iter_mut().enumerate() {
                write_line(&mut f, "P", bins_written, c, in_bin, v);
                v.iter_mut().for_each(|x| *x = 0.0);
            }
            if epp {
                write_line(&mut f, "E", bins_written, 0, in_bin, &e_acc[0]);
                e_acc[0].iter_mut().for_each(|x| *x = 0.0);
            }
            write_line(&mut f, "GB", bins_written, 0, in_bin, &b_acc);
            b_acc.iter_mut().for_each(|x| *x = 0.0);
            f.flush().unwrap();
            bins_written += 1;
            in_bin = 0;
        }
    }
    println!(
        "dispersion_scan L={l} T={nt} beta={beta} therm={therm} meas={meas} every={every} seed={seed} bin={bin} bins={bins_written} gpu={use_gpu} minutes={:.1}{}",
        t0.elapsed().as_secs_f64() / 60.0,
        if epp { " epp" } else { "" }
    );
}
