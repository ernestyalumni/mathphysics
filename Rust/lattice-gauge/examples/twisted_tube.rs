//! SU(2) Wilson theory on a box (L1, L2; l3, l4) with a centre twist in the small plane (2, 3)
//! (directions counted from 0): the plaquettes of plane (2, 3) at x2 = x3 = 0 carry coupling -beta.
//! With this twist the weak-coupling vacuum is the twist-eating flat connection, unique up to the two
//! centre signs of the large directions, and every gluon mode has a nonzero momentum in the small torus.
//! Measurements for YM-R107:
//!   ti    <dims> <beta> <therm> <sweeps> <seed> [orth]   sum_p z_p a0(U_p) = d log Z / d beta, for thermodynamic
//!         integration of kappa = 2 log Z(L1) - log Z(2 L1); orth = 1 adds the twist of the large plane (0, 1)
//!   corr  <dims> <beta> <therm> <sweeps> <seed> <tmax>    correlators in direction 0 of the Polyakov loops that wind the
//!         small directions (one-gluon states) and of the spatial plaquette energy (vacuum channel)
//!   twist <dims> <beta> <intervals> <therm> <sweeps> <seed>   log(Z_{(2,3)+(0,1)} / Z_{(2,3)}) by integration over the
//!         coupling of the (0, 1) stack (Simpson), the vortex ratio of the large plane
//! dims = L1,L2,l3,l4, all even. One thread per process; run several processes for several couplings.
//! `corr` takes an optional last argument `ordered`: start from the twist-eating flat connection instead of a
//! hot start. At large beta a hot start on a long box can freeze a defect, seen as an energy correlation
//! that does not decay.
use lattice_gauge::stats::{jackknife, tau_int};
use lattice_gauge::su2::Quaternion;
use lattice_gauge::wilson::Lattice;

fn signs(l: &Lattice, z01: f64) -> Vec<f64> {
    let mut z = vec![1.0; l.torus.plaquette_count()];
    for p in l.twist_stack(2, 3) {
        z[p] = -1.0;
    }
    for p in l.twist_stack(0, 1) {
        z[p] = z01;
    }
    z
}

/// The twist-eating flat connection for the stack of `signs`: i sigma_1 on the links of direction 2 that leave
/// x2 = 0, i sigma_2 on the links of direction 3 that leave x3 = 0, 1 elsewhere. Then the plaquette of plane
/// (2, 3) at x2 = x3 = 0 is -1 and every other plaquette is 1.
fn twist_eater(l: &mut Lattice) {
    for site in 0..l.torus.site_count() {
        for mu in 0..4 {
            let q = if mu == 2 && l.torus.site_coordinate(site, 2) == 0 {
                Quaternion::new(0.0, 1.0, 0.0, 0.0)
            } else if mu == 3 && l.torus.site_coordinate(site, 3) == 0 {
                Quaternion::new(0.0, 0.0, 1.0, 0.0)
            } else {
                Quaternion::IDENTITY
            };
            let k = l.torus.link_index(site, mu);
            l.links[k] = q;
        }
    }
}

/// Half trace of the product of the links along `mu` through `site`, once around the torus.
fn polyakov(l: &Lattice, site: usize, mu: usize) -> f64 {
    let mut q = Quaternion::IDENTITY;
    let mut s = site;
    for _ in 0..l.torus.side_lengths()[mu] {
        q = q.mul(l.links[l.torus.link_index(s, mu)]);
        s = l.torus.neighbor(s, mu, true);
    }
    q.half_trace()
}

/// Jackknife mean and error of a function of binned vectors (rows = bins).
fn jack<F: Fn(&[f64]) -> f64>(bins: &[Vec<f64>], f: F) -> (f64, f64) {
    let n = bins.len();
    let m = bins[0].len();
    let mut total = vec![0.0; m];
    for b in bins {
        for k in 0..m {
            total[k] += b[k];
        }
    }
    let all: Vec<f64> = total.iter().map(|x| x / n as f64).collect();
    let center = f(&all);
    let mut var = 0.0;
    for b in bins {
        let leave: Vec<f64> = (0..m).map(|k| (total[k] - b[k]) / (n as f64 - 1.0)).collect();
        var += (f(&leave) - center).powi(2);
    }
    (center, (var * (n as f64 - 1.0) / n as f64).sqrt())
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mode = a[1].as_str();
    let dims: Vec<usize> = a[2].split(',').map(|x| x.parse().unwrap()).collect();
    assert_eq!(dims.len(), 4, "dims = L1,L2,l3,l4");
    let beta: f64 = a[3].parse().unwrap();
    match mode {
        "ti" => {
            let (therm, sweeps): (usize, usize) = (a[4].parse().unwrap(), a[5].parse().unwrap());
            let seed: u64 = a[6].parse().unwrap();
            let orth = a.get(7).map(|x| x == "1").unwrap_or(false);
            let mut l = Lattice::hot(&dims, beta, seed, 0).unwrap();
            l.threads = 1;
            l.plaquette_sign = Some(signs(&l, if orth { -1.0 } else { 1.0 }));
            let np = l.torus.plaquette_count() as f64;
            for _ in 0..therm {
                l.update(2);
            }
            let e: Vec<f64> = (0..sweeps)
                .map(|k| {
                    l.update(2);
                    if k % 500 == 499 {
                        l.reunitarize();
                    }
                    l.action_density() * np
                })
                .collect();
            let (m, err) = jackknife(&[&e], 40, |v| v[0]);
            let tau = tau_int(&e, 6.0);
            // beta <S> with S = N_P - E: tends to (number of Gaussian directions)/2 = 9 V / 2 when there is no flat direction
            println!(
                "ti dims={dims:?} orth={orth} beta={beta} sweeps={sweeps} E={m:.6} err={err:.6} tau_int={tau:.2} NP={np} betaS_per_site={:.5}",
                beta * (np - m) / l.torus.site_count() as f64
            );
        }
        "corr" => {
            let (therm, sweeps): (usize, usize) = (a[4].parse().unwrap(), a[5].parse().unwrap());
            let seed: u64 = a[6].parse().unwrap();
            let tmax: usize = a[7].parse().unwrap();
            let ordered = a.get(8).map(|x| x == "ordered").unwrap_or(false);
            let mut l = Lattice::hot(&dims, beta, seed, 0).unwrap();
            l.threads = 1;
            l.plaquette_sign = Some(signs(&l, 1.0));
            if ordered {
                twist_eater(&mut l);
                let np = l.torus.plaquette_count() as f64;
                assert!((l.action_density() * np - np).abs() < 1e-9, "the ordered start is not a zero of the twisted action");
            }
            let z = l.plaquette_sign.clone().unwrap();
            let (l1, l2, l3, l4) = (dims[0], dims[1], dims[2], dims[3]);
            assert!(tmax <= l1 / 2);
            for _ in 0..therm {
                l.update(2);
            }
            let nbins = 40usize;
            let per_bin = sweeps / nbins;
            // row layout: [C3(0..=tmax), C4(0..=tmax), EE(0..=tmax), E]
            let width = 3 * (tmax + 1) + 1;
            let mut bins = vec![vec![0.0; width]; nbins];
            for (b, row) in bins.iter_mut().enumerate() {
                for k in 0..per_bin {
                    l.update(2);
                    if (b * per_bin + k) % 500 == 499 {
                        l.reunitarize();
                    }
                    // time-slice operators
                    let mut o3 = vec![0.0; l1 * l4]; // Polyakov loop along direction 2, summed over x1, per (t, x3)
                    let mut o4 = vec![0.0; l1 * l3]; // Polyakov loop along direction 3, summed over x1, per (t, x2)
                    let mut en = vec![0.0; l1]; // spatial plaquette energy per time slice
                    for t in 0..l1 {
                        for x1 in 0..l2 {
                            for x3 in 0..l4 {
                                o3[t * l4 + x3] += polyakov(&l, l.torus.site_index(&[t, x1, 0, x3]), 2);
                            }
                            for x2 in 0..l3 {
                                o4[t * l3 + x2] += polyakov(&l, l.torus.site_index(&[t, x1, x2, 0]), 3);
                            }
                            for x2 in 0..l3 {
                                for x3 in 0..l4 {
                                    let s = l.torus.site_index(&[t, x1, x2, x3]);
                                    for (mu, nu) in [(1usize, 2usize), (1, 3), (2, 3)] {
                                        let p = l.torus.plaquette_index(s, mu, nu);
                                        en[t] += z[p] * l.plaquette_sum(&[p]);
                                    }
                                }
                            }
                        }
                    }
                    for tau in 0..=tmax {
                        let (mut c3, mut c4, mut ee) = (0.0, 0.0, 0.0);
                        for t in 0..l1 {
                            let u = (t + tau) % l1;
                            for x3 in 0..l4 {
                                c3 += o3[t * l4 + x3] * o3[u * l4 + x3];
                            }
                            for x2 in 0..l3 {
                                c4 += o4[t * l3 + x2] * o4[u * l3 + x2];
                            }
                            ee += en[t] * en[u];
                        }
                        row[tau] += c3 / (l1 * l4) as f64;
                        row[tmax + 1 + tau] += c4 / (l1 * l3) as f64;
                        row[2 * (tmax + 1) + tau] += ee / l1 as f64;
                    }
                    row[width - 1] += en.iter().sum::<f64>() / l1 as f64;
                }
                for v in row.iter_mut() {
                    *v /= per_bin as f64;
                }
            }
            println!("corr dims={dims:?} beta={beta} sweeps={} bins={nbins} ordered={ordered}", nbins * per_bin);
            for (name, off) in [("P3", 0usize), ("P4", tmax + 1)] {
                for tau in 0..=tmax {
                    let (c, e) = jack(&bins, |v| v[off + tau]);
                    let meff = if tau < tmax {
                        let (m, me) = jack(&bins, |v| (v[off + tau] / v[off + tau + 1]).ln());
                        format!(" meff={m:.4}({:.0})", me * 1e4)
                    } else {
                        String::new()
                    };
                    println!("{name} tau={tau} C={c:.6e} err={e:.2e}{meff}");
                }
            }
            let off = 2 * (tmax + 1);
            for tau in 0..=tmax {
                let (c, e) = jack(&bins, |v| v[off + tau] - v[width - 1] * v[width - 1]);
                let meff = if tau < tmax {
                    let (m, me) = jack(&bins, |v| ((v[off + tau] - v[width - 1].powi(2)) / (v[off + tau + 1] - v[width - 1].powi(2))).ln());
                    format!(" meff={m:.4}({:.0})", me * 1e4)
                } else {
                    String::new()
                };
                println!("EE tau={tau} C={c:.6e} err={e:.2e}{meff}");
            }
        }
        "twist" => {
            let n: usize = a[4].parse().unwrap();
            let (therm, sweeps): (usize, usize) = (a[5].parse().unwrap(), a[6].parse().unwrap());
            let seed: u64 = a[7].parse().unwrap();
            let h = 2.0 / n as f64;
            let (mut integral, mut var) = (0.0, 0.0);
            let mut stack_size = 0;
            for i in 0..=n {
                let zz = 1.0 - h * i as f64;
                let mut l = Lattice::hot(&dims, beta, seed + i as u64, 0).unwrap();
                l.threads = 1;
                l.plaquette_sign = Some(signs(&l, zz));
                let stack = l.twist_stack(0, 1);
                stack_size = stack.len();
                for _ in 0..therm {
                    l.update(2);
                }
                let s: Vec<f64> = (0..sweeps)
                    .map(|k| {
                        l.update(2);
                        if k % 500 == 499 {
                            l.reunitarize();
                        }
                        l.plaquette_sum(&stack)
                    })
                    .collect();
                let (m, e) = jackknife(&[&s], 20, |v| v[0]);
                let w = if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 };
                integral += w * m;
                var += (w * e).powi(2);
                eprintln!("z={zz:+.3} <stack a0 sum>={m:.5}({:.0})", e * 1e5);
            }
            let ln_ratio = -beta * integral * h / 3.0;
            let err = beta * var.sqrt() * h / 3.0;
            println!(
                "twist dims={dims:?} beta={beta} intervals={n} sweeps={sweeps}: ln r = {ln_ratio:.5} +- {err:.5}; r = {:.5e}; thin-vortex floor exp(-2 beta |stack|) = {:.5e}",
                ln_ratio.exp(),
                (-2.0 * beta * stack_size as f64).exp()
            );
        }
        _ => panic!("mode must be ti, corr or twist"),
    }
}
