//! Independent oracles for the exact-transfer crate. Values marked "R58 record" are copied from
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R58/controls.tsv at revision 377091b.
use exact_transfer::column::{column_stage_sums, Ring};
use exact_transfer::exact::{fmt_e, fmt_g, gcd, ln, ln_ratio, power_q, q, ratio, to_f64, Q};
use exact_transfer::ladder::{
    endpoint_ratio, enumerate_stages, p58, pb, pref, stage_stats, transfer_stages, window_stage_blocks, Ladder,
};
use num_bigint::BigInt;
use num_traits::One;

#[test]
fn formatting_matches_python() {
    assert_eq!(fmt_g(0.000124992188, 9), "0.000124992188");
    assert_eq!(fmt_g(1e-5, 6), "1e-05");
    assert_eq!(fmt_g(123456789.0, 6), "1.23457e+08");
    assert_eq!(fmt_g(100000.0, 6), "100000");
    assert_eq!(fmt_g(1000000.0, 6), "1e+06");
    assert_eq!(fmt_g(0.5, 12), "0.5");
    assert_eq!(fmt_g(-0.0, 6), "-0");
    assert_eq!(fmt_g(f64::INFINITY, 6), "inf");
    assert_eq!(fmt_g(9.9999995, 6), "10");
    assert_eq!(fmt_e(6.277099765e-07, 9), "6.277099765e-07");
    assert_eq!(fmt_e(1036800.0, 4), "1.0368e+06");
}

#[test]
fn long_integers() {
    let a = BigInt::from(2).pow(200) * BigInt::from(3);
    let b = BigInt::from(2).pow(100) * BigInt::from(9);
    assert_eq!(gcd(&a, &b), BigInt::from(2).pow(100) * BigInt::from(3));
    assert_eq!(gcd(&b, &a), gcd(&a, &b));
    assert_eq!(to_f64(&q("1/3")), 1.0 / 3.0);
    assert!((ln(&q("9")) - 9f64.ln()).abs() < 1e-15);
    // near one the logarithm keeps the small difference: log(1 + 2^-200)
    let near = ratio(&(BigInt::from(2).pow(200) + BigInt::one()), &BigInt::from(2).pow(200));
    assert!((ln(&near) / 2f64.powi(-200) - 1.0).abs() < 1e-15);
    assert!((ln_ratio(&BigInt::from(18), &BigInt::from(2)) - 9f64.ln()).abs() < 1e-15);
    assert_eq!(power_q(&q("4/5"), 3), q("64/125"));
}

#[test]
fn r58_single_site_record() {
    let record = [
        (0, 1, "85/156"), (0, 2, "5881/10124"), (0, 4, "1536541/2480828"),
        (1, 1, "5881/9945"), (1, 2, "142999/215135"), (1, 4, "274188709/369023165"),
        (3, 1, "10755787/16730883"), (3, 2, "274188709/361930469"), (3, 4, "546360046735/620822865551"),
    ];
    let lad = Ladder::new(vec![p58()], &["1"], &["1"]);
    for (s, t, expected) in record {
        assert_eq!(endpoint_ratio(&lad, s, t), q(expected), "s={s} t={t}");
        let e = enumerate_stages(&lad, s, t, &[0]);
        assert_eq!(ratio(&e.sums[1], &e.sums[0]), q(expected));
    }
}

#[test]
fn independent_sites_factorize() {
    // q = (1 + r^t)^(-N) for the symmetric two-state site with excited ratio r = 4/5
    let (s, t) = (2, 3);
    let one = Q::one() / (Q::one() + power_q(&q("4/5"), t));
    let lad = Ladder::new(vec![pref(); 3], &["1"], &["1"]);
    assert_eq!(endpoint_ratio(&lad, s, t), power_q(&one, 3));
    let single = Ladder::new(vec![pref()], &["1"], &["1"]);
    let isolated = stage_stats(&transfer_stages(&single, s, t, &[0]).laws[0]);
    for law in &enumerate_stages(&lad, s, t, &[1, 2, 0]).laws {
        let stage = stage_stats(law);
        assert_eq!(stage.q, one);
        assert_eq!(stage.switch, isolated.switch);
    }
}

#[test]
fn three_contraction_orders_agree() {
    let lad = Ladder::new(vec![pb(), p58(), pb()], &["7/5", "1", "9/8"], &["1", "6/5", "1"]);
    for (s, t, order) in [(1usize, 1usize, [0usize, 1, 2]), (0, 3, [2, 1, 0]), (1, 2, [1, 2, 0])] {
        let e = enumerate_stages(&lad, s, t, &order);
        let tr = transfer_stages(&lad, s, t, &order);
        let columns = column_stage_sums(&lad, s, t, &order);
        assert_eq!(tr.sums, columns);
        let mut product = Q::one();
        for j in 1..=3 {
            let stage = ratio(&e.sums[j], &e.sums[j - 1]);
            assert_eq!(stage, &tr.sums[j] / &tr.sums[j - 1]);
            assert_eq!(stage_stats(&e.laws[j - 1]).switch, stage_stats(&tr.laws[j - 1]).switch);
            product *= stage;
        }
        assert_eq!(product, endpoint_ratio(&lad, s, t));
    }
}

#[test]
fn window_blocks_are_consistent() {
    let lad = Ladder::new(vec![p58(), pb()], &["7/5"], &["6/5"]);
    let (s, t, long) = (3, 6, 9);
    let direct = transfer_stages(&lad, s, t, &[1, 0]);
    let direct_long = transfer_stages(&lad, s, long, &[1, 0]);
    for w in 0..=2 {
        let blocks = window_stage_blocks(&lad, s, t, &[1, 0], w, Some(long));
        for (j, block) in blocks.iter().enumerate() {
            assert_eq!(block.q, &direct.sums[j + 1] / &direct.sums[j]);
            assert_eq!(block.reference.as_ref().unwrap().q, &direct_long.sums[j + 1] / &direct_long.sums[j]);
            assert!(block.inf <= block.cost && block.cost <= block.sup && block.kl >= 0.0);
            if w == 0 {
                // no slice is summed: r is rho itself, so chi2 is the relative variance of rho
                let law = &direct.laws[j];
                let all: Q = law.values().cloned().sum();
                let second: Q = law.iter().map(|(rho, mass)| mass * rho * rho).sum::<Q>() / &all;
                let relative_variance = to_f64(&(second / (&block.q * &block.q) - Q::one()));
                assert!((block.chi2 / relative_variance - 1.0).abs() < 1e-12);
                let stage = stage_stats(law);
                assert!((block.kl - (stage.upper - stage.cost)).abs() < 1e-12);
            }
        }
    }
}

#[test]
fn ring_matches_time_transfer() {
    let site_count = 4;
    let mut ring = Ring::new(&pb(), "7/5", "6/5", 1, 2);
    let weights = ring.weights(site_count);
    let lad = Ladder::new(vec![pb(); site_count], &["7/5"], &["6/5"]);
    let direct = transfer_stages(&lad, 1, 2, &[0, 1, 2, 3]);
    for j in 1..=site_count {
        let stage = ratio(&weights[j], &weights[j - 1]);
        assert_eq!(stage, &direct.sums[j] / &direct.sums[j - 1]);
        assert_eq!(stage_stats(&ring.stage_law(site_count, j)).switch, stage_stats(&direct.laws[j - 1]).switch);
        assert_eq!(ring.block(site_count, j, 0).q, stage);
    }
}
