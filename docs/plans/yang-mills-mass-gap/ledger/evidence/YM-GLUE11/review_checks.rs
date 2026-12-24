// YM-GLUE11: replayable checks for the review of YM-GLUE6h (cd9215d3c) and YM-GLUE6j (49c0cffc9).
//
// Everything here is finite: integer enumeration, exact rational arithmetic in u128, and a few
// floating-point evaluations of elementary functions that are labeled as such.
//
//   A. The child-count matrix of YM-GLUE6h, Section 3, by enumeration of all pairs of steps; the
//      products M w and the bound 55 w; the initial counts; the Perron root (floating point).
//   B. The separation claims of YM-GLUE6h, Section 1 (used again in YM-GLUE6j, Section 1) on
//      explicit periodic lattices with cells of unequal widths and many pinned masks: which
//      plaquettes can meet the source cell, the hidden links, the separator and the far exterior.
//      Also the count of plaquettes that meet both the source cell and the hidden links against
//      the bound 1536 s^3 of YM-GLUE6h (8).
//   C. The arithmetic of YM-GLUE6h (8) at beta = 1/18, s = 32, exactly.
//   D. The variation bound tanh(Delta/4) of YM-GLUE6h, Section 2 (floating point scan), and the
//      thresholds 1/16, 55/64.
//   E. YM-GLUE6j: the counts 80 and 79; the coloring by residues modulo three; the identity
//      r^2 = 1 - h for two inputs and inequality (4), r^2 <= q/(1+q), on random finite channels
//      with random priors; inequality (5), q <= sinh^2(Delta/4); the two examples of Section 2
//      and Section 4; the calibration numbers of Section 5 (floating point).
//
// Build and run:  rustc -O review_checks.rs -o review_checks && ./review_checks > review_checks.txt

use std::collections::HashSet;
use std::sync::atomic::{AtomicU32, Ordering};

// ---------------------------------------------------------------- small helpers

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        self.0 >> 11
    }
    fn unit(&mut self) -> f64 {
        (self.next() as f64 + 0.5) / (1u64 << 53) as f64
    }
}

fn gcd(a: u128, b: u128) -> u128 {
    if b == 0 {
        a
    } else {
        gcd(b, a % b)
    }
}

static FAILURES: AtomicU32 = AtomicU32::new(0);

fn check(ok: bool, what: &str) {
    if ok {
        println!("  ok    {}", what);
    } else {
        println!("  FAIL  {}", what);
        FAILURES.fetch_add(1, Ordering::Relaxed);
    }
}

// ---------------------------------------------------------------- A. child counts

fn steps() -> Vec<[i32; 4]> {
    let mut v = Vec::new();
    for a in -1..=1 {
        for b in -1..=1 {
            for c in -1..=1 {
                for d in -1..=1 {
                    if (a, b, c, d) != (0, 0, 0, 0) {
                        v.push([a, b, c, d]);
                    }
                }
            }
        }
    }
    v
}

fn weight(s: &[i32; 4]) -> usize {
    s.iter().filter(|x| **x != 0).count()
}

fn part_a() {
    println!("A. Child counts of YM-GLUE6h, Section 3");
    let all = steps();
    check(all.len() == 80, "a cell has 80 neighbors at maximum distance one");
    let stated: [[u64; 4]; 4] = [[1, 6, 12, 8], [2, 11, 20, 12], [3, 15, 25, 14], [4, 18, 28, 15]];
    let mut m = [[0u64; 4]; 4];
    let mut independent_of_representative = true;
    for i in 1..=4 {
        let mut first: Option<[u64; 4]> = None;
        for d in all.iter().filter(|d| weight(d) == i) {
            // A child step e is allowed when the child is outside the pinned box of the parent:
            // the sum of the two steps has maximum norm at least two.
            let mut row = [0u64; 4];
            for e in &all {
                let far = (0..4).any(|k| (d[k] + e[k]).abs() >= 2);
                if far {
                    row[weight(e) - 1] += 1;
                }
            }
            match first {
                None => first = Some(row),
                Some(r) => {
                    if r != row {
                        independent_of_representative = false;
                    }
                }
            }
        }
        m[i - 1] = first.unwrap();
    }
    check(independent_of_representative, "the row depends only on the number of nonzero coordinates of the incoming step");
    check(m == stated, "M = (1 6 12 8 / 2 11 20 12 / 3 15 25 14 / 4 18 28 15) by enumeration");
    println!("        row sums (free neighbors when only the parent box is pinned): {:?}", m.iter().map(|r| r.iter().sum::<u64>()).collect::<Vec<_>>());
    let w = [10u64, 16, 20, 23];
    let mw: Vec<u64> = m.iter().map(|r| r.iter().zip(&w).map(|(a, b)| a * b).sum()).collect();
    check(mw == vec![530, 872, 1092, 1233], "M w = (530, 872, 1092, 1233) for w = (10, 16, 20, 23)");
    check(mw.iter().zip(&w).all(|(a, b)| *a <= 55 * b), "M w <= 55 w componentwise");
    let worst = mw.iter().zip(&w).map(|(a, b)| *a as f64 / *b as f64).fold(0.0, f64::max);
    println!("        largest ratio (M w)_i / w_i = {:.4}", worst);
    let initial = [8u64, 24, 32, 16];
    let total: u64 = initial.iter().zip(&w).map(|(a, b)| a * b).sum();
    check(total == 1472, "initial counts (8, 24, 32, 16) against w give 1472");
    check(1472 < 3 * 550, "1472 / (10 * 55) < 3");
    // Perron root by power iteration (floating point, for information).
    let mut v = [1.0f64; 4];
    let mut root = 0.0;
    for _ in 0..200 {
        let mut u = [0.0f64; 4];
        for i in 0..4 {
            for j in 0..4 {
                u[i] += m[i][j] as f64 * v[j];
            }
        }
        root = u.iter().cloned().fold(0.0, f64::max);
        for i in 0..4 {
            v[i] = u[i] / root;
        }
    }
    println!("        Perron root of M = {:.6} (floating point); right eigenvector {:.4?}", root, v);
    println!("        so the recursion closes for tanh(Delta/4) < 1/{:.4}, that is Delta < {:.6}", root, 4.0 * (1.0 / root).atanh());
    println!("        and the stated sufficient value Delta <= 1/16 = 0.0625 gives 55 tanh(1/64) = {:.6}", 55.0 * (1.0f64 / 64.0).tanh());
}

// ---------------------------------------------------------------- B. geometry

struct Lattice {
    widths: [Vec<usize>; 4],
    side: [usize; 4],
    cell_of: [Vec<usize>; 4], // coordinate -> cell index on that axis
    lo: [Vec<usize>; 4],      // cell index -> first coordinate
}

impl Lattice {
    fn new(widths: [Vec<usize>; 4]) -> Lattice {
        let mut side = [0usize; 4];
        let mut cell_of: [Vec<usize>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
        let mut lo: [Vec<usize>; 4] = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
        for k in 0..4 {
            let mut x = 0;
            for (c, w) in widths[k].iter().enumerate() {
                lo[k].push(x);
                for _ in 0..*w {
                    cell_of[k].push(c);
                }
                x += w;
            }
            side[k] = x;
        }
        Lattice { widths, side, cell_of, lo }
    }
    fn cells(&self, k: usize) -> usize {
        self.widths[k].len()
    }
    fn circ(&self, k: usize, a: usize, b: usize) -> usize {
        let n = self.side[k];
        let d = (a + n - b) % n;
        d.min(n - d)
    }
    fn cell_circ(&self, k: usize, a: usize, b: usize) -> usize {
        let n = self.cells(k);
        let d = (a + n - b) % n;
        d.min(n - d)
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Kind {
    Source,    // C
    Separator, // Sigma: free cell of the box, anchor on the outermost site layer of the box
    Hidden,    // I: other links of free cells of the box
    PinBox,    // z: pinned cells of the box other than C
    FarFree,   // R
    FarPin,    // pinned cells outside the box
}

fn cell_index(lat: &Lattice, site: &[usize; 4]) -> [usize; 4] {
    [lat.cell_of[0][site[0]], lat.cell_of[1][site[1]], lat.cell_of[2][site[2]], lat.cell_of[3][site[3]]]
}

fn cell_key(lat: &Lattice, c: &[usize; 4]) -> usize {
    ((c[0] * lat.cells(1) + c[1]) * lat.cells(2) + c[2]) * lat.cells(3) + c[3]
}

// Runs every check of part B for one source cell and one pinned mask; returns the number of
// plaquettes that meet both the source cell and the hidden links.
fn geometry_case(lat: &Lattice, s: usize, source: [usize; 4], pinned: &HashSet<usize>, label: &str) -> (bool, u64) {
    // Box of the source: three cells per axis. Its outermost site layer on axis k consists of the
    // first coordinate of the lower neighbor cell and the last coordinate of the upper neighbor cell.
    let mut box_lo = [0usize; 4];
    let mut box_hi = [0usize; 4];
    for k in 0..4 {
        let n = lat.cells(k);
        let below = (source[k] + n - 1) % n;
        let above = (source[k] + 1) % n;
        box_lo[k] = lat.lo[k][below];
        box_hi[k] = (lat.lo[k][above] + lat.widths[k][above] - 1) % lat.side[k];
    }
    let kind_of = |site: &[usize; 4]| -> Kind {
        let c = cell_index(lat, site);
        let in_box = (0..4).all(|k| lat.cell_circ(k, c[k], source[k]) <= 1);
        let is_pinned = pinned.contains(&cell_key(lat, &c));
        if c == source {
            Kind::Source
        } else if in_box {
            if is_pinned {
                Kind::PinBox
            } else if (0..4).any(|k| site[k] == box_lo[k] || site[k] == box_hi[k]) {
                Kind::Separator
            } else {
                Kind::Hidden
            }
        } else if is_pinned {
            Kind::FarPin
        } else {
            Kind::FarFree
        }
    };
    let mut ok = true;
    let mut both_source_hidden = 0u64;
    let mut min_source_separator = usize::MAX;
    let mut min_touching_hidden_separator = usize::MAX;
    let mut separator_anchors: Vec<[usize; 4]> = Vec::new();
    let mut free_cells_with_separator: HashSet<usize> = HashSet::new();
    let mut free_cells: HashSet<usize> = HashSet::new();
    let mut source_anchors: Vec<[usize; 4]> = Vec::new();
    let mut hidden_touching_source: Vec<[usize; 4]> = Vec::new();
    let sd = lat.side;
    for x0 in 0..sd[0] {
        for x1 in 0..sd[1] {
            for x2 in 0..sd[2] {
                for x3 in 0..sd[3] {
                    let a = [x0, x1, x2, x3];
                    let ka = kind_of(&a);
                    match ka {
                        Kind::Separator => {
                            separator_anchors.push(a);
                            free_cells_with_separator.insert(cell_key(lat, &cell_index(lat, &a)));
                            free_cells.insert(cell_key(lat, &cell_index(lat, &a)));
                        }
                        Kind::Hidden => {
                            free_cells.insert(cell_key(lat, &cell_index(lat, &a)));
                        }
                        Kind::Source => source_anchors.push(a),
                        _ => {}
                    }
                    for mu in 0..4 {
                        for nu in (mu + 1)..4 {
                            // The four links of the plaquette are anchored at a, a+mu, a+nu (a twice).
                            let mut b = a;
                            b[mu] = (b[mu] + 1) % sd[mu];
                            let mut c = a;
                            c[nu] = (c[nu] + 1) % sd[nu];
                            let kinds = [ka, kind_of(&b), kind_of(&c)];
                            let has = |k: Kind| kinds.iter().any(|x| *x == k);
                            if has(Kind::Source) && has(Kind::Separator) {
                                ok = false;
                            }
                            if has(Kind::Source) && has(Kind::FarFree) {
                                ok = false;
                            }
                            if has(Kind::Hidden) && has(Kind::FarFree) {
                                ok = false;
                            }
                            // A term that touches a hidden link reads only the box.
                            if has(Kind::Hidden) && (has(Kind::FarFree) || has(Kind::FarPin)) {
                                ok = false;
                            }
                            // A term that touches the source and no hidden link reads only the source
                            // and pinned cells of the box (the factor H_z(x) of YM-GLUE6j).
                            if has(Kind::Source) && !has(Kind::Hidden) && kinds.iter().any(|x| *x != Kind::Source && *x != Kind::PinBox) {
                                ok = false;
                            }
                            if has(Kind::Source) && has(Kind::Hidden) {
                                both_source_hidden += 1;
                                for (site, k) in [(a, kinds[0]), (b, kinds[1]), (c, kinds[2])] {
                                    if k == Kind::Hidden {
                                        hidden_touching_source.push(site);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    let dist = |p: &[usize; 4], q: &[usize; 4]| (0..4).map(|k| lat.circ(k, p[k], q[k])).max().unwrap();
    // Distances are checked against a sample when the lists are long (all pairs otherwise).
    let stride = (separator_anchors.len() / 4000).max(1);
    for p in &source_anchors {
        for q in separator_anchors.iter().step_by(stride) {
            min_source_separator = min_source_separator.min(dist(p, q));
        }
    }
    for p in hidden_touching_source.iter().step_by((hidden_touching_source.len() / 2000).max(1)) {
        for q in separator_anchors.iter().step_by(stride) {
            min_touching_hidden_separator = min_touching_hidden_separator.min(dist(p, q));
        }
    }
    if !separator_anchors.is_empty() {
        if min_source_separator < s {
            ok = false;
        }
        if !hidden_touching_source.is_empty() && min_touching_hidden_separator + 1 < s {
            ok = false;
        }
    }
    // Every free cell of the box carries separator links, so the telescoping over cells is exhaustive.
    if free_cells != free_cells_with_separator {
        ok = false;
    }
    if both_source_hidden > 1536 * (s as u64).pow(3) {
        ok = false;
    }
    if !ok {
        println!("  FAIL  geometry case {}", label);
        FAILURES.fetch_add(1, Ordering::Relaxed);
    }
    (ok, both_source_hidden)
}

fn part_b() {
    println!("B. Separation claims of YM-GLUE6h Section 1 and YM-GLUE6j Section 1 on explicit lattices");
    let configs: Vec<(usize, [Vec<usize>; 4], &str)> = vec![
        (2, [vec![2, 2, 2, 2, 2], vec![2, 3, 2, 3, 2], vec![3, 3, 2, 2, 3], vec![2, 2, 3, 2, 2, 3]], "s = 2, widths in [2, 3]"),
        (3, [vec![3, 3, 3, 3, 3], vec![3, 5, 4, 3, 5], vec![5, 3, 3, 4, 3], vec![3, 4, 5, 3, 3]], "s = 3, widths in [3, 5]"),
    ];
    let all = steps();
    for (s, widths, label) in configs {
        let lat = Lattice::new(widths);
        let cells = [lat.cells(0), lat.cells(1), lat.cells(2), lat.cells(3)];
        let mut cases = 0u32;
        let mut passed = 0u32;
        let mut largest = 0u64;
        let mut rng = Lcg(20261224 + s as u64);
        for source in [[2usize, 2, 2, 2], [0, 4, 1, 3], [1, 0, 0, 2]] {
            // (i) no pins at all
            let mut masks: Vec<(HashSet<usize>, String)> = vec![(HashSet::new(), "no pins".to_string())];
            // (ii) the whole box of a parent, for two parents of each type
            let parents: [[i32; 4]; 8] = [[1, 0, 0, 0], [0, 0, -1, 0], [1, 1, 0, 0], [0, -1, 1, 0], [1, -1, 1, 0], [-1, -1, 0, -1], [1, 1, 1, 1], [-1, 1, -1, 1]];
            for d in parents.iter() {
                let mut pinned = HashSet::new();
                let mut parent = [0usize; 4];
                for k in 0..4 {
                    parent[k] = (source[k] as i32 - d[k] + cells[k] as i32) as usize % cells[k];
                }
                for e in all.iter().chain(std::iter::once(&[0, 0, 0, 0])) {
                    let mut c = [0usize; 4];
                    for k in 0..4 {
                        c[k] = (parent[k] as i32 + e[k] + cells[k] as i32) as usize % cells[k];
                    }
                    if c != source {
                        pinned.insert(cell_key(&lat, &c));
                    }
                }
                masks.push((pinned, format!("parent box, step {:?}", d)));
            }
            // (iii) the time band of the source
            let mut band = HashSet::new();
            for c1 in 0..cells[1] {
                for c2 in 0..cells[2] {
                    for c3 in 0..cells[3] {
                        let c = [source[0], c1, c2, c3];
                        if c != source {
                            band.insert(cell_key(&lat, &c));
                        }
                    }
                }
            }
            masks.push((band.clone(), "time band".to_string()));
            // (iv) pseudo-random masks, with and without the band
            for density in [0.15f64, 0.4, 0.7] {
                for with_band in [false, true] {
                    let mut pinned = if with_band { band.clone() } else { HashSet::new() };
                    for c0 in 0..cells[0] {
                        for c1 in 0..cells[1] {
                            for c2 in 0..cells[2] {
                                for c3 in 0..cells[3] {
                                    let c = [c0, c1, c2, c3];
                                    if c != source && rng.unit() < density {
                                        pinned.insert(cell_key(&lat, &c));
                                    }
                                }
                            }
                        }
                    }
                    masks.push((pinned, format!("random mask, density {}, band {}", density, with_band)));
                }
            }
            for (pinned, name) in &masks {
                let (ok, count) = geometry_case(&lat, s, source, pinned, &format!("{}; source {:?}; {}", label, source, name));
                cases += 1;
                if ok {
                    passed += 1;
                }
                largest = largest.max(count);
            }
        }
        check(passed == cases, &format!("{}: {} of {} cases (3 sources, parent boxes, band, random masks) satisfy all separation claims", label, passed, cases));
        println!("        largest number of plaquettes meeting both C and I: {} (bound 1536 s^3 = {})", largest, 1536 * s.pow(3));
    }
}

// ---------------------------------------------------------------- C. arithmetic of (8)

fn part_c() {
    println!("C. YM-GLUE6h (8) at beta = 1/18, s = 32");
    // Delta <= 1536 s^3 * 12 beta * (9 beta)^(s-1) / (1 - 9 beta), with 9 beta = 1/2.
    let s: u128 = 32;
    let mut num: u128 = 1536 * s * s * s * 12; // times beta = 1/18, times (1/2)^31, divided by 1/2
    let mut den: u128 = 18 * (1u128 << 31);
    num *= 2;
    let g = gcd(num, den);
    num /= g;
    den /= g;
    println!("        right side of (8) = {}/{}", num, den);
    check(num == 1 && den == 32, "the right side of (8) equals 1/32 exactly");
    let q = (1.0f64 / 128.0).sinh().powi(2);
    println!("        sinh^2(1/128) = {:.6e}; 1/16383 = {:.6e}", q, 1.0 / 16383.0);
    check(q <= 1.0 / 16383.0, "sinh^2(1/128) <= 1/16383 (floating point)");
}

// ---------------------------------------------------------------- D. variation bound

fn part_d() {
    println!("D. The variation bound of YM-GLUE6h, Section 2 (floating point)");
    let mut worst: f64 = 0.0;
    for delta in [0.01f64, 0.0625, 0.4, 1.0, 3.0, 10.0] {
        let rho = delta.exp();
        // Density ratio in [u, rho u] with mean one: the largest variation distance at given u is
        // (rho u - 1)(1 - u) / ((rho - 1) u) for 1/rho <= u <= 1.
        let mut best: f64 = 0.0;
        let n = 200000;
        for i in 0..=n {
            let u = 1.0 / rho + (1.0 - 1.0 / rho) * i as f64 / n as f64;
            best = best.max((rho * u - 1.0) * (1.0 - u) / ((rho - 1.0) * u));
        }
        let claim = (delta / 4.0).tanh();
        worst = worst.max((best - claim).abs());
        println!("        Delta = {:>7.4}: scan maximum {:.9}, tanh(Delta/4) = {:.9}", delta, best, claim);
    }
    check(worst < 1e-8, "the maximum over the admissible range equals tanh(Delta/4)");
    check((1.0f64 / 64.0).tanh() < 1.0 / 64.0, "tanh(1/64) < 1/64, so Delta <= 1/16 gives lambda = 55/64");
    println!("        log(64/55) = {:.6}", (64.0f64 / 55.0).ln());
}

// ---------------------------------------------------------------- E. YM-GLUE6j

// Second largest eigenvalue of a symmetric positive semidefinite matrix by Jacobi rotations.
fn eigenvalues(mut a: Vec<Vec<f64>>) -> Vec<f64> {
    let n = a.len();
    for _ in 0..200 {
        let mut off = 0.0;
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    off += a[i][j] * a[i][j];
                }
            }
        }
        if off < 1e-28 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = 0.5 * (2.0 * a[p][q]).atan2(a[q][q] - a[p][p]);
                let (s, c) = theta.sin_cos();
                for k in 0..n {
                    let (akp, akq) = (a[k][p], a[k][q]);
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (a[p][k], a[q][k]);
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
            }
        }
    }
    let mut e: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    e.sort_by(|x, y| y.partial_cmp(x).unwrap());
    e
}

fn overlap(p: &[f64], pp: &[f64], u: f64) -> f64 {
    p.iter().zip(pp).map(|(a, b)| a * b / ((1.0 - u) * a + u * b)).sum()
}

// max over u in [0, 1] of 1/h - 1 for two rows; h is convex in u.
fn pair_odds(p: &[f64], pp: &[f64]) -> (f64, f64) {
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    for _ in 0..200 {
        let m1 = lo + (hi - lo) / 3.0;
        let m2 = hi - (hi - lo) / 3.0;
        if overlap(p, pp, m1) < overlap(p, pp, m2) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    let u = 0.5 * (lo + hi);
    (1.0 / overlap(p, pp, u) - 1.0, u)
}

fn max_correlation_sq(prior: &[f64], rows: &[Vec<f64>]) -> f64 {
    let k = rows.len();
    let n = rows[0].len();
    let marginal: Vec<f64> = (0..n).map(|x| (0..k).map(|y| prior[y] * rows[y][x]).sum()).collect();
    // A(y, x) = prior_y p_y(x) / sqrt(prior_y m(x)); A A^T has eigenvalues 1, r^2, ...
    let mut b = vec![vec![0.0; k]; k];
    for y in 0..k {
        for yp in 0..k {
            b[y][yp] = (0..n).map(|x| (prior[y] * prior[yp]).sqrt() * rows[y][x] * rows[yp][x] / marginal[x]).sum();
        }
    }
    let e = eigenvalues(b);
    if e.len() > 1 {
        e[1].max(0.0)
    } else {
        0.0
    }
}

fn part_e() {
    println!("E. YM-GLUE6j");
    check(3usize.pow(4) - 1 == 80 && 80 - 1 == 79, "first step at most 80 children, later steps at most 79 (the previous center is pinned)");
    check(5usize.pow(4) - 1 == 624, "at most 624 other centers within two steps, so 625 colors by the greedy rule");
    // Coloring by residues modulo three on (Z/6)^4 and (Z/9)^2 x (Z/6)^2.
    let mut coloring_ok = true;
    for sides in [[6usize, 6, 6, 6], [9, 9, 6, 6]] {
        let total: usize = sides.iter().product();
        for a in (0..total).step_by(7) {
            let pa = [a % sides[0], (a / sides[0]) % sides[1], (a / (sides[0] * sides[1])) % sides[2], a / (sides[0] * sides[1] * sides[2])];
            for b in 0..total {
                if a == b {
                    continue;
                }
                let pb = [b % sides[0], (b / sides[0]) % sides[1], (b / (sides[0] * sides[1])) % sides[2], b / (sides[0] * sides[1] * sides[2])];
                if (0..4).all(|k| pa[k] % 3 == pb[k] % 3) {
                    let d = (0..4)
                        .map(|k| {
                            let x = (pa[k] + sides[k] - pb[k]) % sides[k];
                            x.min(sides[k] - x)
                        })
                        .max()
                        .unwrap();
                    if d < 3 {
                        coloring_ok = false;
                    }
                }
            }
        }
    }
    check(coloring_ok, "cells with equal residues modulo three are at distance at least three, so their one-step boxes are disjoint (81 colors)");

    // Two inputs: r^2 = 1 - h, and the supremum over priors of r^2/(1 - r^2) is q.
    let mut rng = Lcg(49);
    let mut worst_identity: f64 = 0.0;
    let mut worst_four: f64 = f64::NEG_INFINITY; // largest r^2 - q/(1+q) over all trials
    let mut worst_five: f64 = f64::NEG_INFINITY; // largest q - sinh^2(Delta/4)
    let mut trials = 0u32;
    for trial in 0..4000 {
        let k = 2 + (trial % 4) as usize; // inputs y
        let n = 2 + (trial % 5) as usize; // outputs x
        let spread = [1.0, 3.0, 8.0][(trial % 3) as usize];
        let rows: Vec<Vec<f64>> = (0..k)
            .map(|_| {
                let raw: Vec<f64> = (0..n).map(|_| (spread * (rng.unit() - 0.5)).exp()).collect();
                let t: f64 = raw.iter().sum();
                raw.iter().map(|x| x / t).collect()
            })
            .collect();
        // q = max over pairs and u; Delta = max log cross ratio of the kernel.
        let mut q: f64 = 0.0;
        let mut delta: f64 = 0.0;
        for y in 0..k {
            for yp in (y + 1)..k {
                let (odds, u) = pair_odds(&rows[y], &rows[yp]);
                q = q.max(odds);
                let r2 = max_correlation_sq(&[1.0 - u, u], &[rows[y].clone(), rows[yp].clone()]);
                worst_identity = worst_identity.max((r2 - (1.0 - overlap(&rows[y], &rows[yp], u))).abs());
                for x in 0..n {
                    for xp in 0..n {
                        delta = delta.max((rows[y][x] * rows[yp][xp] / (rows[y][xp] * rows[yp][x])).ln());
                    }
                }
            }
        }
        worst_five = worst_five.max(q - (delta / 4.0).sinh().powi(2));
        for _ in 0..5 {
            let raw: Vec<f64> = (0..k).map(|_| (6.0 * (rng.unit() - 0.5)).exp()).collect();
            let t: f64 = raw.iter().sum();
            let prior: Vec<f64> = raw.iter().map(|x| x / t).collect();
            let r2 = max_correlation_sq(&prior, &rows);
            worst_four = worst_four.max(r2 - q / (1.0 + q));
            trials += 1;
        }
    }
    println!("        two inputs: largest |r^2 - (1 - h)| over 4000 random channels = {:.3e}", worst_identity);
    check(worst_identity < 1e-9, "r^2 = 1 - h for a binary prior");
    println!("        {} random priors on 4000 random channels: largest r^2 - q/(1+q) = {:.3e}", trials, worst_four);
    check(worst_four < 1e-9, "inequality (4): r^2 <= q/(1+q) for every prior tried");
    println!("        largest q - sinh^2(Delta/4) = {:.3e}", worst_five);
    check(worst_five < 1e-9, "inequality (5): q <= sinh^2(Delta/4)");

    // Example of Section 2: an event of probability eta in one row and eta^2 in the other.
    let mut example_ok = true;
    for eta in [0.3f64, 0.1, 0.01, 0.001] {
        let (q, _) = pair_odds(&[eta, 1.0 - eta], &[eta * eta, 1.0 - eta * eta]);
        if q > eta / (1.0 - eta) {
            example_ok = false;
        }
    }
    check(example_ok, "rows (eta, 1 - eta), (eta^2, 1 - eta^2): q <= eta/(1 - eta) although the log cross ratio diverges");
    // Example of Section 4: a fair binary symmetric channel with correlation sqrt(2/3) has q = 2.
    let c = (2.0f64 / 3.0).sqrt();
    let (q, u) = pair_odds(&[(1.0 + c) / 2.0, (1.0 - c) / 2.0], &[(1.0 - c) / 2.0, (1.0 + c) / 2.0]);
    println!("        symmetric channel with correlation sqrt(2/3): q = {:.9} at u = {:.6}", q, u);
    check((q - 2.0).abs() < 1e-7 && (u - 0.5).abs() < 1e-4, "that channel has q = 2, attained at u = 1/2");
    // Calibration numbers of Section 5.
    let q = (0.1f64).sinh().powi(2);
    println!("        sinh^2(1/10) = {:.6}; 1/99 = {:.6}; 1/79 = {:.6}", q, 1.0 / 99.0, 1.0 / 79.0);
    check(q <= 1.0 / 99.0, "Delta_z <= 2/5 gives q <= 1/99 < 1/79");
    println!("        rates: log(99/79)/2 = {:.6} per cell; log(16383/79)/64 = {:.6} per site at s = 32", (99.0f64 / 79.0).ln() / 2.0, (16383.0f64 / 79.0).ln() / 64.0);
    println!("        (1/79)^81 = 10^{:.1}: the probability that pins with q >= 1 may have at most under (8)", -81.0 * (79.0f64).log10());
}

fn main() {
    println!("YM-GLUE11 review checks for YM-GLUE6h (cd9215d3c) and YM-GLUE6j (49c0cffc9)");
    part_a();
    part_b();
    part_c();
    part_d();
    part_e();
    let failures = FAILURES.load(Ordering::Relaxed);
    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("{} CHECK(S) FAILED", failures);
        std::process::exit(1);
    }
}
