// Finite probability tables for the coarse-to-fine entropy comparison.
fn purity(joint: &[f64], side: usize) -> f64 {
    let mut value = 0.0;
    for x in 0..side {
        for z in 0..side {
            let overlap: f64 = (0..side)
                .map(|y| (joint[x * side + y] * joint[z * side + y]).sqrt())
                .sum();
            value += overlap * overlap;
        }
    }
    value
}

fn relative_entropy(law: &[f64], reference: &[f64]) -> f64 {
    law.iter().zip(reference).filter(|(p, _)| **p > 0.0)
        .map(|(p, q)| p * (p / q).ln()).sum()
}

fn angle(purity: f64) -> f64 {
    ((1.0 - purity).max(0.0) / 2.0).sqrt().asin()
}

fn main() {
    let reference = [0.34, 0.16, 0.16, 0.34];
    for shifted_root in [false, true] {
        let coarse = if shifted_root { [0.31, 0.14, 0.19, 0.36] } else { reference };
        for hidden in [0.0, 0.8] {
            let mut law = [0.0; 16];
            let mut lifted = [0.0; 16];
            let uniform = [0.25; 4];
            let mut conditional_cost = 0.0;
            for u in 0..2 {
                for v in 0..2 {
                    let idx = 2 * u + v;
                    let corr = hidden * if u == v { 1.0 } else { 0.5 };
                    let conditional = [
                        (1.0 + corr) / 4.0, (1.0 - corr) / 4.0,
                        (1.0 - corr) / 4.0, (1.0 + corr) / 4.0,
                    ];
                    conditional_cost += coarse[idx] * relative_entropy(&conditional, &uniform);
                    for a in 0..2 {
                        for b in 0..2 {
                            let fine = (2 * u + a) * 4 + 2 * v + b;
                            law[fine] = coarse[idx] * conditional[2 * a + b];
                            lifted[fine] = reference[idx] / 4.0;
                        }
                    }
                }
            }
            let coarse_purity = purity(&reference, 2);
            let fine_purity = purity(&law, 4);
            let direct = relative_entropy(&law, &lifted);
            let decomposed = relative_entropy(&coarse, &reference) + conditional_cost;
            let change = (angle(fine_purity) - angle(coarse_purity)).abs();
            let bound = (-direct).exp().clamp(0.0, 1.0).acos();
            assert!((direct - decomposed).abs() < 1e-12);
            assert!((purity(&lifted, 4) - coarse_purity).abs() < 1e-12);
            assert!(change <= bound + 1e-12);
            if !shifted_root {
                if hidden == 0.0 {
                    assert!(change < 1e-12);
                } else {
                    assert!(fine_purity < coarse_purity);
                }
            }
            println!("shifted={shifted_root} hidden={hidden:.1} entropy={direct:.9} angle_change={change:.9} bound={bound:.9}");
        }
    }
    let x: f64 = 4.6;
    let first_term = (1..=25).fold(1.0, |term, i| term * x / (i as f64));
    let envelope = 2.0 * 62208.0 * first_term / (1.0 - x / 26.0);
    assert!((0.000360..0.000362).contains(&envelope));
    println!("two-volume truncation envelope={envelope:.12}");
}
