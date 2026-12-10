// z2_lemma_plane.rs — Lemma 1 and the plane step on the three-dimensional Z2 gauge theory.
//
// The closed-surface enumeration is the one in the YM-R116 programs z2_tables.rs and
// z2_transfer.rs: plaquettes are coordinates over GF(2), closed surfaces are the kernel
// of the link coboundary, and the vortex is the parity of the overlap with the stack of
// 01-plaquettes at spatial position (0, 0). Even and odd area counts are integers.
// A plaquette weight cosh(beta) + sinh(beta) * sigma contributes the common factor
// 2^{3V} (cosh beta)^{3V} to Z and to Z^v. That factor cancels in delta, in a doubling
// cost, and in kappa between two boxes. The sums that remain are the polynomials
// sum_k even[k] t^k and sum_k odd[k] t^k at t = tanh(beta).
//
// Part V checks the enumeration against a sum over link configurations, at integer
// weights A + B sigma, as z2_tables.rs does.
// Part C compares six values of delta with ledger/evidence/YM-R118/transverse_z2.txt.
// Part L tests Lemma 1 on boxes that file does not list.
// Part P tests the plane step on couplings and lengths that file does not list.
//
// Build and run from the repository root. Binaries are built in a scratch folder
// outside the repository.
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R118g/z2_lemma_plane.rs -o build/z2_lemma_plane
//   nice -n 19 build/z2_lemma_plane

use std::collections::HashMap;

const PLANES: [(usize, usize); 3] = [(0, 1), (0, 2), (1, 2)];

struct Surfaces {
    even: Vec<u64>,
    odd: Vec<u64>,
    dim: usize,
    plaquettes: usize,
}

fn volume(n: [usize; 3]) -> usize {
    n[0] * n[1] * n[2]
}

fn site(n: [usize; 3], mut x: [usize; 3]) -> usize {
    for i in 0..3 {
        x[i] %= n[i];
    }
    x[0] + n[0] * (x[1] + n[1] * x[2])
}

fn plaquette_index(n: [usize; 3], plane: usize, x: [usize; 3]) -> usize {
    plane * volume(n) + site(n, x)
}

fn plaquette_links(n: [usize; 3], plane: usize, x: [usize; 3]) -> [usize; 4] {
    let (d1, d2) = PLANES[plane];
    let mut head = x;
    head[d1] += 1;
    let mut side = x;
    side[d2] += 1;
    [
        d1 * volume(n) + site(n, x),
        d2 * volume(n) + site(n, head),
        d1 * volume(n) + site(n, side),
        d2 * volume(n) + site(n, x),
    ]
}

fn twist_stack(n: [usize; 3]) -> u128 {
    let mut mask = 0u128;
    for x2 in 0..n[2] {
        mask |= 1u128 << plaquette_index(n, 0, [0, 0, x2]);
    }
    mask
}

fn coboundary_rows(n: [usize; 3]) -> Vec<u128> {
    let n_links = 3 * volume(n);
    let mut rows = vec![0u128; n_links];
    for plane in 0..3 {
        for x0 in 0..n[0] {
            for x1 in 0..n[1] {
                for x2 in 0..n[2] {
                    let p = plaquette_index(n, plane, [x0, x1, x2]);
                    for link in plaquette_links(n, plane, [x0, x1, x2]) {
                        rows[link] ^= 1u128 << p;
                    }
                }
            }
        }
    }
    rows
}

fn kernel_basis(original: &[u128], n_cols: usize) -> Vec<u128> {
    let mut rows = original.to_vec();
    let mut pivot_of_row: Vec<Option<usize>> = vec![None; rows.len()];
    let mut rank = 0usize;
    for col in 0..n_cols {
        let mut pivot = None;
        for r in rank..rows.len() {
            if ((rows[r] >> col) & 1) == 1 {
                pivot = Some(r);
                break;
            }
        }
        if let Some(p) = pivot {
            rows.swap(rank, p);
            for r in 0..rows.len() {
                if r != rank && ((rows[r] >> col) & 1) == 1 {
                    let mask = rows[rank];
                    rows[r] ^= mask;
                }
            }
            pivot_of_row[rank] = Some(col);
            rank += 1;
        }
    }
    let mut pivot_row = vec![None; n_cols];
    for r in 0..rank {
        if let Some(col) = pivot_of_row[r] {
            pivot_row[col] = Some(r);
        }
    }
    let mut basis = Vec::new();
    for col in 0..n_cols {
        if pivot_row[col].is_none() {
            let mut vector = 1u128 << col;
            for c in 0..n_cols {
                if let Some(r) = pivot_row[c] {
                    if ((rows[r] >> col) & 1) == 1 {
                        vector ^= 1u128 << c;
                    }
                }
            }
            basis.push(vector);
        }
    }
    basis
}

fn count_surfaces(n: [usize; 3]) -> Surfaces {
    let vol = volume(n);
    let n_plaq = 3 * vol;
    assert!(n_plaq < 128, "plaquette mask does not fit in u128");
    let rows = coboundary_rows(n);
    let basis = kernel_basis(&rows, n_plaq);
    for &vector in &basis {
        assert!(rows.iter().all(|row| (row & vector).count_ones() % 2 == 0));
    }
    let twist = twist_stack(n);
    assert_eq!(twist.count_ones() as usize, n[2]);
    let dim = basis.len();
    assert!(dim <= 26, "dim {} is past the enumeration bound", dim);
    let mut even = vec![0u64; n_plaq + 1];
    let mut odd = vec![0u64; n_plaq + 1];
    let mut surface = 0u128;
    let total = 1u64 << dim;
    for step in 0..total {
        if step > 0 {
            let bit = step.trailing_zeros() as usize;
            surface ^= basis[bit];
        }
        let area = surface.count_ones() as usize;
        if (surface & twist).count_ones() % 2 == 0 {
            even[area] += 1;
        } else {
            odd[area] += 1;
        }
    }
    Surfaces {
        even,
        odd,
        dim,
        plaquettes: n_plaq,
    }
}

fn horner(coeff: &[u64], t: f64) -> f64 {
    let mut acc = 0.0f64;
    for &ck in coeff.iter().rev() {
        acc = acc.mul_add(t, ck as f64);
    }
    acc
}

fn parts(s: &Surfaces, t: f64) -> (f64, f64) {
    (horner(&s.even, t), horner(&s.odd, t))
}

/// delta = log(even + odd) - log(even - odd), evaluated as 2 artanh(odd/even).
fn delta_eo(even: f64, odd: f64) -> f64 {
    let r = odd / even;
    r.ln_1p() - (-r).ln_1p()
}

fn log_plain(even: f64, odd: f64) -> f64 {
    (even + odd).ln()
}

fn pow_u(mut base: u128, mut exp: usize) -> u128 {
    let mut acc = 1u128;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = acc.checked_mul(base).expect("power overflow");
        }
        exp >>= 1;
        if exp > 0 {
            base = base.checked_mul(base).expect("power overflow");
        }
    }
    acc
}

fn eval_integer(s: &Surfaces, big_a: u128, big_b: u128) -> (u128, u128) {
    let p = s.plaquettes;
    let mut even_sum = 0u128;
    let mut odd_sum = 0u128;
    for k in 0..=p {
        let term = pow_u(big_a, p - k).checked_mul(pow_u(big_b, k)).expect("term");
        even_sum = even_sum
            .checked_add(term.checked_mul(s.even[k] as u128).expect("even"))
            .expect("even sum");
        odd_sum = odd_sum
            .checked_add(term.checked_mul(s.odd[k] as u128).expect("odd"))
            .expect("odd sum");
    }
    assert!(even_sum >= odd_sum);
    (even_sum + odd_sum, even_sum - odd_sum)
}

fn brute_3d(n: [usize; 3], big_a: u128, big_b: u128, twisted: bool) -> u128 {
    let n_links = 3 * volume(n);
    assert!(n_links <= 24);
    let plus = big_a + big_b;
    let minus = big_a - big_b;
    let mut plaquettes = Vec::new();
    for plane in 0..3 {
        for x0 in 0..n[0] {
            for x1 in 0..n[1] {
                for x2 in 0..n[2] {
                    let links = plaquette_links(n, plane, [x0, x1, x2]);
                    let flip = twisted && plane == 0 && x0 == 0 && x1 == 0;
                    plaquettes.push((links, flip));
                }
            }
        }
    }
    let mut total = 0u128;
    let last = 1u32 << n_links;
    for mask in 0..last {
        let mut weight = 1u128;
        for &(links, flip) in &plaquettes {
            let mut negatives = 0u32;
            for link in links {
                negatives ^= (mask >> link) & 1;
            }
            let favorable = (negatives == 0) ^ flip;
            let factor = if favorable { plus } else { minus };
            weight = weight.checked_mul(factor).expect("brute weight");
        }
        total = total.checked_add(weight).expect("brute total");
    }
    total
}

struct Store {
    map: HashMap<[usize; 3], Surfaces>,
}

impl Store {
    fn new() -> Store {
        Store {
            map: HashMap::new(),
        }
    }

    fn get(&mut self, shape: [usize; 3]) -> &Surfaces {
        if !self.map.contains_key(&shape) {
            let vol = volume(shape);
            eprintln!(
                "enumerating {}x{}x{} volume {} dim_if_formula {}",
                shape[0],
                shape[1],
                shape[2],
                vol,
                vol + 2
            );
            let count = count_surfaces(shape);
            self.map.insert(shape, count);
        }
        &self.map[&shape]
    }
}

fn mark(checks: &mut u32, failures: &mut u32, name: &str, ok: bool) {
    *checks += 1;
    if !ok {
        *failures += 1;
        println!("FAIL: {}", name);
    } else {
        println!("ok: {}", name);
    }
}

fn sci(x: f64) -> String {
    format!("{:.6e}", x)
}

fn main() {
    let mut checks = 0u32;
    let mut failures = 0u32;
    let mut store = Store::new();

    println!("# Part V: kernel dimension and the configuration sum");
    println!("# dim = volume + 2 is the check stated by z2_tables.rs");
    let dim_shapes = [
        [2usize, 2, 1],
        [2, 2, 2],
        [2, 2, 4],
        [2, 3, 1],
        [2, 3, 2],
        [2, 3, 4],
        [3, 3, 2],
        [1, 2, 1],
        [1, 2, 2],
        [1, 2, 4],
        [1, 2, 8],
        [1, 3, 1],
        [1, 3, 2],
        [1, 3, 4],
        [1, 3, 8],
        [1, 4, 1],
        [1, 4, 2],
        [1, 4, 4],
        [2, 4, 1],
        [2, 4, 2],
        [2, 4, 3],
        [2, 2, 3],
        [1, 2, 3],
    ];
    for shape in dim_shapes {
        let count = store.get(shape);
        let vol = volume(shape);
        let enumerated = count.even.iter().sum::<u64>() + count.odd.iter().sum::<u64>();
        println!(
            "GEOMETRY {}x{}x{} dim={} volume_plus_2={} surfaces={}",
            shape[0], shape[1], shape[2], count.dim, vol + 2, enumerated
        );
        mark(
            &mut checks,
            &mut failures,
            &format!("dim = volume + 2 for {}x{}x{}", shape[0], shape[1], shape[2]),
            count.dim == vol + 2,
        );
        mark(
            &mut checks,
            &mut failures,
            &format!("Gray code covers the kernel {}x{}x{}", shape[0], shape[1], shape[2]),
            enumerated == (1u64 << count.dim),
        );
        mark(
            &mut checks,
            &mut failures,
            &format!("empty surface is the even area-zero class {}x{}x{}", shape[0], shape[1], shape[2]),
            count.even[0] == 1 && count.odd[0] == 0,
        );
    }

    println!("# configuration sum = 2^(3 volume) * (even polynomial ± odd polynomial)");
    for &(big_a, big_b) in &[(2u128, 1u128), (5u128, 4u128)] {
        for &shape in &[[2usize, 2, 1], [2, 2, 2]] {
            let count = store.get(shape);
            let (plain, vortex) = eval_integer(count, big_a, big_b);
            let scale = 1u128 << (3 * volume(shape));
            let brute_plain = brute_3d(shape, big_a, big_b, false);
            let brute_vortex = brute_3d(shape, big_a, big_b, true);
            mark(
                &mut checks,
                &mut failures,
                &format!(
                    "brute plain {}x{}x{} A={} B={}",
                    shape[0], shape[1], shape[2], big_a, big_b
                ),
                plain.checked_mul(scale) == Some(brute_plain),
            );
            mark(
                &mut checks,
                &mut failures,
                &format!(
                    "brute vortex {}x{}x{} A={} B={}",
                    shape[0], shape[1], shape[2], big_a, big_b
                ),
                vortex.checked_mul(scale) == Some(brute_vortex),
            );
        }
    }

    println!();
    println!("# Part C: six archived values of delta(2l) from transverse_z2.txt");
    println!("# columns: shape beta archived recomputed (recomputed-archived)/archived");
    println!("# values at least 1e-7 are compared to seven printed digits");
    println!("# the 3x3x2 value at beta 0.10 is the one the note says is relatively high");
    // (l1, l2, length, beta, archived, seven-digit comparison)
    let archived: [(usize, usize, usize, f64, f64, bool); 6] = [
        (2, 2, 2, 0.10, 3.953468e-4, true),
        (2, 2, 4, 0.10, 7.903576e-4, true),
        (2, 2, 4, 0.20, 1.235783e-2, true),
        (2, 3, 4, 0.20, 4.864322e-4, true),
        (2, 3, 4, 0.30, 5.598289e-3, true),
        (3, 3, 2, 0.10, 3.889161e-9, false),
    ];
    for &(l1, l2, length, beta, expected, seven) in &archived {
        let count = store.get([l1, l2, length]);
        let t = beta.tanh();
        let (e, o) = parts(count, t);
        let got = delta_eo(e, o);
        let relative = (got - expected) / expected;
        println!(
            "COMPARE {}x{}x{} beta {:.2} archived {} recomputed {} relative {}",
            l1,
            l2,
            length,
            beta,
            sci(expected),
            sci(got),
            sci(relative)
        );
        let tol = if seven { 6.0e-7 } else { 5.0e-4 };
        mark(
            &mut checks,
            &mut failures,
            &format!(
                "delta {}x{}x{} beta {:.2} within {}",
                l1, l2, length, beta, sci(tol)
            ),
            relative.abs() < tol && got > 0.0,
        );
    }

    println!();
    println!("# Part L: Lemma 1 on cases absent from transverse_z2.txt");
    println!("# Q = p(l) + delta(2l). The bound is tested only when Q <= 1/9.");
    println!("# columns: slice beta l Q inside/outside steps_tested max_ratio identity_residual");
    // (l1, l2, beta, base l, highest power already enumerated: lengths l, 2l, ..., 2^m l)
    // (l1, l2, beta, base length, highest power: lengths base, 2 base, ..., 2^steps base).
    // Rows with Q > 1/9 are printed and are not tests of the implication.
    let lemma_cases: [(usize, usize, f64, usize, usize); 11] = [
        (2, 2, 0.15, 1, 2),
        (1, 2, 0.28, 1, 3),
        (2, 2, 0.05, 1, 2),
        (2, 2, 0.08, 1, 2),
        (2, 2, 0.09, 1, 2),
        (2, 3, 0.08, 1, 2),
        (1, 2, 0.02, 1, 3),
        (1, 2, 0.05, 1, 3),
        (1, 2, 0.12, 2, 2),
        (1, 3, 0.03, 1, 3),
        (1, 3, 0.08, 2, 2),
    ];
    let archive_beta = [0.10f64, 0.20, 0.30, 0.40, 0.50, 0.60];
    let archive_slice = [(2usize, 2usize), (2, 3), (2, 4), (3, 3)];
    let mut lemma_inside = 0u32;
    let mut lemma_worst = 0.0f64;
    for &(l1, l2, beta, base, steps) in &lemma_cases {
        let on_archive_slice = archive_slice.contains(&(l1, l2));
        let on_archive_beta = archive_beta.iter().any(|b| (b - beta).abs() < 1e-12);
        mark(
            &mut checks,
            &mut failures,
            &format!("Lemma 1 case {}x{} beta {:.2} l {} is not an archived row", l1, l2, beta, base),
            !(on_archive_slice && on_archive_beta),
        );
        let t = beta.tanh();
        let mut plain = Vec::new();
        let mut vortex_log = Vec::new();
        let mut deltas = Vec::new();
        for s in 0..=steps {
            let length = base * (1usize << s);
            let count = store.get([l1, l2, length]);
            let (e, o) = parts(count, t);
            plain.push(log_plain(e, o));
            vortex_log.push((e - o).ln());
            deltas.push(delta_eo(e, o));
        }
        // Costs of doubling the base once: index 0 -> index 1.
        let p = 2.0 * plain[0] - plain[1];
        let q = 2.0 * vortex_log[0] - vortex_log[1];
        let d1 = deltas[0];
        let d2 = deltas[1];
        let big_q = p + d2;
        let identity = d2 - (2.0 * d1 + q - p);
        mark(
            &mut checks,
            &mut failures,
            &format!("signs {}x{} beta {:.2} l {}", l1, l2, beta, base),
            p >= -1e-9 && q >= -1e-9 && d1 >= -1e-12 && d2 >= -1e-12,
        );
        mark(
            &mut checks,
            &mut failures,
            &format!("doubling identity {}x{} beta {:.2} l {} residual {}", l1, l2, beta, base, sci(identity.abs())),
            identity.abs() < 1e-9,
        );
        if q <= 1.0 / 9.0 && steps >= 2 {
            let q2 = 2.0 * vortex_log[1] - vortex_log[2];
            mark(
                &mut checks,
                &mut failures,
                &format!("sharp estimate {}x{} beta {:.2} l {}", l1, l2, beta, base),
                q2 <= (29.0 / 50.0) * q * q + 1e-12,
            );
        }
        let mut worst = 0.0f64;
        let mut tested = 0u32;
        let inside = big_q <= 1.0 / 9.0;
        if inside {
            lemma_inside += 1;
        }
        for i in 1..=steps - 1 {
            // i as in transverse_z2.rs: delta(2^{i+1} l) <= 2^i (delta(2l) + (3/10) Q^2).
            // That is the lemma at its index i+1. The i=1 case of the lemma is 0 <= (3/10) Q^2.
            let lhs = deltas[i + 1];
            let rhs = (1u32 << i) as f64 * (d2 + 0.3 * big_q * big_q);
            let ratio = if rhs > 0.0 { lhs / rhs } else { f64::INFINITY };
            worst = worst.max(ratio);
            tested += 1;
            if inside {
                mark(
                    &mut checks,
                    &mut failures,
                    &format!(
                        "Lemma 1 {}x{} beta {:.2} l {} i {} ratio {}",
                        l1,
                        l2,
                        beta,
                        base,
                        i,
                        sci(ratio)
                    ),
                    lhs <= rhs * (1.0 + 1e-9) + 1e-15 && rhs > 0.0,
                );
                lemma_worst = lemma_worst.max(ratio);
            }
        }
        println!(
            "LEMMA {}x{} beta {:.2} l {} Q {} {} steps_tested {} max_ratio {} identity {}",
            l1,
            l2,
            beta,
            base,
            sci(big_q),
            if inside { "INSIDE" } else { "OUTSIDE" },
            tested,
            if tested == 0 { sci(0.0) } else { sci(worst) },
            sci(identity.abs())
        );
    }
    mark(
        &mut checks,
        &mut failures,
        "at least one new Lemma 1 case has Q <= 1/9",
        lemma_inside >= 1,
    );

    println!();
    println!("# Part P: the plane step at n = 1, on couplings absent from transverse_z2.txt");
    println!("# kappa = 2 log Z(1,2,l) - log Z(2,2,l). The bounds are tested only for kappa <= 1/19.");
    println!("# columns: beta l kappa rho(1,2) base_bound rho(2,4) step_bound ratio");
    let plane_cases: [(f64, usize); 7] = [
        (0.03, 1),
        (0.05, 1),
        (0.07, 1),
        (0.04, 2),
        (0.05, 2),
        (0.09, 2),
        (0.05, 3),
    ];
    let archive_plane_beta = [0.06f64, 0.08, 0.10, 0.12, 0.14];
    let mut plane_inside = 0u32;
    let mut plane_worst = 0.0f64;
    for &(beta, ell) in &plane_cases {
        let archived = archive_plane_beta.iter().any(|b| (b - beta).abs() < 1e-12);
        mark(
            &mut checks,
            &mut failures,
            &format!("plane case beta {:.2} l {} is not an archived coupling", beta, ell),
            !archived,
        );
        let t = beta.tanh();
        let eval = |store: &mut Store, shape: [usize; 3]| {
            let count = store.get(shape);
            let (e, o) = parts(count, t);
            (log_plain(e, o), o / e)
        };
        let (f12, r12) = eval(&mut store, [1, 2, ell]);
        let (f22, _) = eval(&mut store, [2, 2, ell]);
        let (_, r24) = eval(&mut store, [2, 4, ell]);
        let kappa = 2.0 * f12 - f22;
        mark(
            &mut checks,
            &mut failures,
            &format!("kappa nonnegative beta {:.2} l {}", beta, ell),
            kappa >= -1e-12,
        );
        if kappa > 1.0 / 19.0 {
            println!(
                "PLANE beta {:.2} l {} kappa {} OUTSIDE 1/19",
                beta,
                ell,
                sci(kappa)
            );
            continue;
        }
        plane_inside += 1;
        let y = kappa.exp() - 1.0;
        let base = 0.5 * y * (1.0 + y * y);
        let step = r12.powi(4) * ((68.0 / 25.0) * kappa).exp();
        let ratio = r24 / step;
        plane_worst = plane_worst.max(ratio);
        mark(
            &mut checks,
            &mut failures,
            &format!("(B) beta {:.2} l {}", beta, ell),
            r12 <= base * (1.0 + 1e-9) && r12 >= -1e-15,
        );
        mark(
            &mut checks,
            &mut failures,
            &format!("plane step beta {:.2} l {} ratio {}", beta, ell, sci(ratio)),
            r24 <= step * (1.0 + 1e-9) && step > 0.0,
        );
        println!(
            "PLANE beta {:.2} l {} kappa {} rho12 {} base {} rho24 {} step {} ratio {}",
            beta,
            ell,
            sci(kappa),
            sci(r12),
            sci(base),
            sci(r24),
            sci(step),
            sci(ratio)
        );
    }
    mark(
        &mut checks,
        &mut failures,
        "at least one new plane case has kappa <= 1/19",
        plane_inside >= 1,
    );

    println!();
    println!(
        "lemma cases inside Q<=1/9: {}   largest ratio {}",
        lemma_inside,
        sci(lemma_worst)
    );
    println!(
        "plane cases inside kappa<=1/19: {}   largest rho/step {}",
        plane_inside,
        sci(plane_worst)
    );
    println!("checks: {}   failures: {}", checks, failures);
    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
    }
}
