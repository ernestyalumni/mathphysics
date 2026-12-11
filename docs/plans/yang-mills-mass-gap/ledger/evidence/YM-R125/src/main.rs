use lattice_gauge::cochain::{
    link_coboundary_rank, odd_cube_count, plane_slice_intersection_count, thooft_surface,
};
use lattice_gauge::torus::Torus;
use lattice_gauge::z2_code::{brute_force, Box as GaugeBox};

fn check_torus(sides: &[usize]) {
    let torus = Torus::new(sides).unwrap();
    let dimension = torus.link_count() - link_coboundary_rank(&torus);
    assert_eq!(dimension, torus.site_count() + 3);
    let generators: Vec<_> = (1..4).map(|j| thooft_surface(&torus, 0, j)).collect();
    for label in 0..8 {
        let mut surface = vec![false; torus.plaquette_count()];
        for (i, generator) in generators.iter().enumerate() {
            if label & (1 << i) != 0 {
                for (face, &member) in surface.iter_mut().zip(generator) {
                    *face ^= member;
                }
            }
        }
        assert_eq!(odd_cube_count(&torus, &surface), 0);
        for j in 1..4 {
            let pairing = plane_slice_intersection_count(&torus, &surface, 0, j, 0) % 2;
            assert_eq!(pairing, (label >> (j - 1)) & 1);
        }
    }
    println!("sides={sides:?} log2_flat={dimension}, temporal classes checked=8");
}

fn check_link_histogram(sides: &[usize]) {
    let lattice = GaugeBox::new(sides);
    let faces = lattice.sites;
    let flat = 1u64 << (lattice.sites + 1);
    for twisted in [false, true] {
        let mask = if twisted { lattice.twist_mask(0, 1) } else { 0 };
        let histogram = brute_force(&lattice, mask, 1);
        let mut coefficient = 1u64;
        for (degree, &count) in histogram.iter().enumerate() {
            let expected = if degree % 2 == usize::from(twisted) { flat * coefficient } else { 0 };
            assert_eq!(count, expected);
            if degree < faces {
                coefficient = coefficient * (faces - degree) as u64 / (degree + 1) as u64;
            }
        }
    }
    println!("sides={sides:?} all twist/degree histogram entries agree");
}

fn main() {
    check_torus(&[2, 4, 4, 4]);
    check_torus(&[4, 4, 4, 4]);
    check_link_histogram(&[2, 2]);
    check_link_histogram(&[4, 2]);
    assert!(16u128.pow(21) < 4 * 15u128.pow(21));
    let largest = 0.24 * 2f64.powi(4) * 2f64.powi(-8);
    assert!((largest - 3.0 / 200.0).abs() < 1e-15);
    let lower = 8f64.ln() - (1.0 + (3.0f64 / 197.0).powi(2)).ln();
    assert!(lower > 2.079 && lower < 2.080);
    println!("nontrivial-class upper bound={largest:.6} cost lower bound={lower:.8}");
}
