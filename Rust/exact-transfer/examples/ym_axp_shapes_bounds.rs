//! YM-AXP: the windows of the two-dimensional Z2 control as sets of coarse plaquettes, and the
//! bound of the layer recursion for them.
//!
//! Geometry (the definitions of `ym_ax1_averaged_x.rs`, here on the plane instead of a torus):
//! block side 2, cube of fine side n' = 2q with base point in one of four classes; a fine link
//! belongs to the cube if its base point does; a coarse link (X, d) is in T if one of its two
//! fine links is in the cube; R is the set of coarse plaquettes with a link in T; a fine
//! plaquette is touched if one of its links is in the cube; a coarse plaquette of R is cut if
//! one of its four fine plaquettes is untouched; I is R without the cut plaquettes.
//!
//! Section A checks the description of R, of the cut set and of I as boxes with at most one
//! corner removed. Section B evaluates the bound
//!   sum over positions of (d_R - d_I) <= delta * sum over positions of d_R
//! that follows from the layer recursion: removing one layer of `area` cells from a box of
//! `side` layers keeps at least the fraction 1 - 1/Gamma_side, Gamma_2 = 1,
//! Gamma_s = 1 + (1 - rho_s)^2 Gamma_{s-1}, rho_s = sinh(area t)/sinh((s-1) area t),
//! t = -log(tau^4). The uniform version uses rho_s <= 1/(s-1).

use std::collections::BTreeSet;

type Cell = (i64, i64);

struct Checks {
    passed: usize,
    failed: usize,
}

impl Checks {
    fn record(&mut self, condition: bool, label: &str) {
        if condition {
            self.passed += 1;
            println!("  [pass] {label}");
        } else {
            self.failed += 1;
            println!("  [FAIL] {label}");
        }
    }
}

struct Window {
    region: BTreeSet<Cell>,
    cut: BTreeSet<Cell>,
}

fn window(base: Cell, q: i64) -> Window {
    let side = 2 * q;
    let in_cube = |x: Cell| x.0 >= base.0 && x.0 < base.0 + side && x.1 >= base.1 && x.1 < base.1 + side;
    // Coarse link at coarse point X in direction d: fine links based at 2X and 2X + e_d.
    let in_t = |coarse: Cell, direction: usize| {
        let x = (2 * coarse.0, 2 * coarse.1);
        let next = if direction == 0 { (x.0 + 1, x.1) } else { (x.0, x.1 + 1) };
        in_cube(x) || in_cube(next)
    };
    let touched = |y: Cell| in_cube(y) || in_cube((y.0 + 1, y.1)) || in_cube((y.0, y.1 + 1));
    let mut region = BTreeSet::new();
    let mut cut = BTreeSet::new();
    for first in -4..(q + 5) {
        for second in -4..(q + 5) {
            let coarse = (first, second);
            let member = in_t(coarse, 0)
                || in_t((first + 1, second), 1)
                || in_t((first, second + 1), 0)
                || in_t(coarse, 1);
            if !member {
                continue;
            }
            region.insert(coarse);
            let mut count = 0;
            for i in 0..2 {
                for j in 0..2 {
                    if touched((2 * first + i, 2 * second + j)) {
                        count += 1;
                    }
                }
            }
            if count < 4 {
                cut.insert(coarse);
            }
        }
    }
    Window { region, cut }
}

fn rectangle(first: std::ops::Range<i64>, second: std::ops::Range<i64>) -> BTreeSet<Cell> {
    let mut cells = BTreeSet::new();
    for a in first {
        for b in second.clone() {
            cells.insert((a, b));
        }
    }
    cells
}

/// Expected (R, I) for the class, as boxes with at most one corner removed.
fn expected(base: Cell, q: i64) -> (BTreeSet<Cell>, BTreeSet<Cell>) {
    match base {
        (0, 0) => {
            let mut region = rectangle(-1..q, -1..q);
            region.remove(&(-1, -1));
            (region, rectangle(0..q, 0..q))
        }
        (1, 0) => (rectangle(0..(q + 1), -1..q), rectangle(0..q, 0..q)),
        (0, 1) => (rectangle(-1..q, 0..(q + 1)), rectangle(0..q, 0..q)),
        _ => {
            let mut interior = rectangle(0..q, 0..q);
            interior.remove(&(0, 0));
            (rectangle(0..(q + 1), 0..(q + 1)), interior)
        }
    }
}

/// Fraction kept when one layer of `area` cells is removed from a box of `side` layers.
fn kept(side: usize, area: usize, t: Option<f64>) -> f64 {
    if side < 2 {
        return 0.0;
    }
    let mut gamma = 1.0;
    for s in 3..=side {
        let rho = match t {
            Some(t) => {
                let a = area as f64 * t;
                // sinh(a)/sinh((s-1) a) without overflow.
                let k = (s - 1) as f64;
                ((a - k * a).exp()) * (1.0 - (-2.0 * a).exp()) / (1.0 - (-2.0 * k * a).exp())
            }
            None => 1.0 / (s - 1) as f64,
        };
        gamma = 1.0 + (1.0 - rho) * (1.0 - rho) * gamma;
    }
    1.0 - 1.0 / gamma
}

/// delta for the four classes: (aligned, shifted in one direction, shifted in both).
fn deltas(q: usize, t: Option<f64>) -> (f64, f64, f64) {
    // Aligned class: R inside the box (q+1) x (q+1), contains the box (q+1) x q; I = q x q.
    let aligned = 1.0 - kept(q + 1, q + 1, t) * kept(q + 1, q, t);
    // One shift: R = (q+1) x (q+1), I = q x q.
    let one = 1.0 - kept(q + 1, q + 1, t) * kept(q + 1, q, t);
    // Two shifts: R = (q+1) x (q+1), I contains (q-1) x q.
    let two = 1.0 - kept(q + 1, q + 1, t) * kept(q + 1, q, t) * kept(q, q, t);
    (aligned, one, two)
}

fn square_sum(n: usize) -> f64 {
    (n * (n + 1) * (2 * n + 1)) as f64 / 6.0
}

fn main() {
    let mut checks = Checks { passed: 0, failed: 0 };
    println!("YM-AXP: windows of the two-dimensional control and the bound of the layer recursion");
    println!();
    println!("## A. Shapes, q = n'/2 = 1, ..., 64");
    let classes: [Cell; 4] = [(0, 0), (1, 0), (0, 1), (1, 1)];
    let mut shapes_agree = true;
    let mut counts_agree = true;
    for q in 1..=64i64 {
        for base in classes {
            let found = window(base, q);
            let (region, interior) = expected(base, q);
            let found_interior: BTreeSet<Cell> = found.region.difference(&found.cut).cloned().collect();
            if found.region != region || found_interior != interior {
                shapes_agree = false;
                println!("  mismatch at q = {q}, base {base:?}");
            }
            let (expected_region, expected_cut) = match base {
                (0, 0) => (q * q + 2 * q, 2 * q),
                (1, 1) => ((q + 1) * (q + 1), 2 * q + 2),
                _ => ((q + 1) * (q + 1), 2 * q + 1),
            };
            if found.region.len() as i64 != expected_region || found.cut.len() as i64 != expected_cut {
                counts_agree = false;
            }
        }
    }
    checks.record(
        shapes_agree,
        "aligned class: R = box (q+1)^2 without one corner, I = box q^2; one shift: R = box (q+1)^2, I = box q^2; two shifts: R = box (q+1)^2, I = box q^2 without one corner",
    );
    checks.record(
        counts_agree,
        "|R| = q^2 + 2q, (q+1)^2, (q+1)^2, (q+1)^2 and |C| = 2q, 2q+1, 2q+1, 2q+2 for the four classes",
    );
    let fraction = |q: i64| {
        let total_cut: usize = classes.iter().map(|&base| window(base, q).cut.len()).sum();
        let total: usize = classes.iter().map(|&base| window(base, q).region.len()).sum();
        total_cut as f64 / total as f64
    };
    checks.record(
        (fraction(2) - 20.0 / 35.0).abs() < 1e-12 && (fraction(4) - 0.36364).abs() < 1e-5 && (fraction(32) - 0.05970).abs() < 1e-5,
        "fraction of cut plaquettes 20/35, 0.36364, 0.05970 at n' = 4, 8, 64, as in YM-AX1",
    );

    println!();
    println!("## B. The bound delta = 1 - (product of kept fractions), by class");
    println!("  uniform in the coupling (rho_s <= 1/(s-1)); closed form 1 - K K, 1 - K K, 1 - K K K' with K = S2(q-1)/S2(q), K' = S2(q-2)/S2(q-1)");
    let mut closed_form_agrees = true;
    let mut below_eighteen = true;
    for n in [4usize, 8, 16, 32, 64, 128, 256, 1024] {
        let q = n / 2;
        let (aligned, one, two) = deltas(q, None);
        let k = square_sum(q - 1) / square_sum(q);
        let k_prime = if q >= 2 { square_sum(q - 2) / square_sum(q - 1) } else { 0.0 };
        if (aligned - (1.0 - k * k)).abs() > 1e-12 || (two - (1.0 - k * k * k_prime)).abs() > 1e-12 {
            closed_form_agrees = false;
        }
        if n as f64 * two >= 18.0 {
            below_eighteen = false;
        }
        println!(
            "    n' = {n:4}: aligned {aligned:.5}, one shift {one:.5}, two shifts {two:.5}; n' x largest = {:.3}",
            n as f64 * two
        );
    }
    checks.record(closed_form_agrees, "the recursion with rho_s = 1/(s-1) reproduces the closed form");
    checks.record(below_eighteen, "n' times the uniform bound is below 18 for n' = 4, ..., 1024");
    let mut all_q = true;
    for q in 2..=4096usize {
        let (_, _, two) = deltas(q, None);
        if 2.0 * q as f64 * two >= 18.0 {
            all_q = false;
        }
    }
    checks.record(all_q, "n' times the uniform bound is below 18 for every even n' from 4 to 8192");

    println!();
    println!("  with the correlation of the coupling, largest class; columns n' = 4, 8, 16, 32, 64, 128; entries n' x delta");
    let mut never_above_uniform = true;
    for (label, tau) in [("1/2", 0.5f64), ("9/10", 0.9), ("99/100", 0.99), ("999/1000", 0.999), ("9999/10000", 0.9999)] {
        let t = -4.0 * tau.ln();
        let mut line = format!("    tau = {label:>10}:");
        for n in [4usize, 8, 16, 32, 64, 128] {
            let q = n / 2;
            let (_, _, two) = deltas(q, Some(t));
            let (_, _, uniform) = deltas(q, None);
            if two > uniform + 1e-12 {
                never_above_uniform = false;
            }
            line.push_str(&format!(" {:7.3}", n as f64 * two));
        }
        println!("{line}");
    }
    checks.record(never_above_uniform, "the bound at a given coupling never exceeds the uniform one");

    println!();
    println!("Summary: {} passed, {} failed", checks.passed, checks.failed);
    if checks.failed > 0 {
        std::process::exit(1);
    }
}
