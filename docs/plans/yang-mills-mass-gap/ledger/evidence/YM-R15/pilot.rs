mod character;
mod glued;
mod philox;
mod su2;
mod torus;
mod wilson;

use glued::GluedLattice;

fn comparisons() {
    for d in [2, 4] {
        let n = 2;
        let stages = 2 * (d - 1) * 4usize.pow(d as u32 - 1);
        for stage in [0, stages / 2, stages - 1] {
            let (mut l, old, new) = GluedLattice::temporal_stage(d, n, 2.4, 91000, stage).unwrap();
            assert_eq!(
                l.plaquettes.len(),
                l.torus.site_count() * l.torus.plane_count() + 1
            );
            if stage == 0 || stage == stages - 1 {
                let mut sides = vec![4; d];
                if stage == 0 {
                    sides[d - 1] = 2;
                }
                let mut ordinary = wilson::Lattice::cold(&sides, 2.4, 0, 0).unwrap();
                let links = ordinary.links.len();
                let count = ordinary.torus.site_count() * ordinary.torus.plane_count();
                let mut score = 0.0;
                for copy in l.links.chunks_exact(links) {
                    ordinary.links.copy_from_slice(copy);
                    score += ordinary.plaquette() * count as f64;
                }
                let skip = if stage == 0 { new } else { old };
                let actual: f64 = (0..l.plaquettes.len())
                    .filter(|&p| p != skip)
                    .map(|p| l.plaquette_value(p))
                    .sum();
                assert!((actual - score).abs() < 1e-10);
            }
            let mut test_links: Vec<_> = (0..2 * d + 1)
                .map(|i| i * (4usize.pow(d as u32) - 1) / (2 * d))
                .collect();
            test_links.extend(l.plaquettes[old].links);
            test_links.extend(l.plaquettes[new].links);
            for link in test_links {
                let score = |l: &GluedLattice| {
                    (0..l.plaquettes.len())
                        .map(|p| {
                            let w = if p == old || p == new { 0.5 } else { 1.0 };
                            w * l.plaquette_value(p)
                        })
                        .sum::<f64>()
                };
                let before = score(&l);
                let u = l.links[link];
                let w = l.staple(link);
                l.links[link] = su2::Quaternion::IDENTITY;
                let delta = score(&l) - before;
                l.links[link] = u;
                assert!((delta - (w.half_trace() - u.mul(w).half_trace())).abs() < 1e-10);
            }
        }
    }
    let (mut l, old, new) = GluedLattice::temporal_stage(2, 2, 0.0, 91001, 0).unwrap();
    for _ in 0..32 {
        l.update(2);
        let loghalf = 0.5 * l.beta * (l.plaquette_value(new) - l.plaquette_value(old));
        assert_eq!((loghalf.exp(), (-loghalf).exp()), (1.0, 1.0));
    }
}

fn conditional_factors(l: &mut GluedLattice, links: &[usize]) -> (f64, f64) {
    let mut factors = [0.0; 2];
    for &link in links {
        let mut values = [0.0; 3];
        for (i, lambda) in [1.0, 0.0, 0.5].iter().enumerate() {
            l.lambda = *lambda;
            let x = l.beta * l.staple(link).norm_sq().sqrt();
            values[i] = if x == 0.0 {
                1.0
            } else {
                2.0 * character::bessel_i(1, x) / x
            };
        }
        for i in 0..2 {
            factors[i] += values[i] / values[2];
        }
    }
    (
        factors[0] / links.len() as f64,
        factors[1] / links.len() as f64,
    )
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    if args.len() == 2 && args[1] == "check" {
        comparisons();
        return;
    }
    let conditional = args.len() == 4 && args[3] == "conditional";
    assert!(args.len() == 3 || conditional);
    let coupling: usize = args[1].parse().unwrap();
    let replica: u64 = args[2].parse().unwrap();
    let beta = [2.4, 4.0][coupling];
    assert!(replica < 4);
    let exact = 2.0 * character::torus_log_z_2d(beta, 8) - character::torus_log_z_2d(beta, 16);
    println!("# beta={beta} replica={replica} exact_kappa={exact:.15}");
    if conditional {
        println!("stage\tblock\tplus\tminus\tconditional_plus\tconditional_minus");
    } else {
        println!("stage\tblock\tplus\tminus");
    }
    for stage in 0..8 {
        let seed = 951000 + 1000 * coupling as u64 + 100 * replica + stage as u64;
        let (mut l, old, new) = GluedLattice::temporal_stage(2, 2, beta, seed, stage).unwrap();
        let shared: Vec<_> = l.plaquettes[old]
            .links
            .iter()
            .copied()
            .filter(|k| l.plaquettes[new].links.contains(k))
            .collect();
        assert_eq!(shared.len(), 3);
        for _ in 0..2000 {
            l.update(2);
        }
        for block in 0..32 {
            let (mut plus, mut minus) = (0.0, 0.0);
            let (mut cp, mut cm) = (0.0, 0.0);
            for _ in 0..256 {
                l.update(2);
                let loghalf = (beta / 2.0) * (l.plaquette_value(new) - l.plaquette_value(old));
                plus += loghalf.exp();
                minus += (-loghalf).exp();
                if conditional {
                    let factors = conditional_factors(&mut l, &shared);
                    cp += factors.0;
                    cm += factors.1;
                }
            }
            if conditional {
                println!(
                    "{stage}\t{block}\t{:.15}\t{:.15}\t{:.15}\t{:.15}",
                    plus / 256.0,
                    minus / 256.0,
                    cp / 256.0,
                    cm / 256.0
                );
                continue;
            }
            println!(
                "{stage}\t{block}\t{:.15}\t{:.15}",
                plus / 256.0,
                minus / 256.0
            );
        }
    }
}
