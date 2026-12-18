//! YM-L1: two small computations on the law of the block variables of the factor-two
//! straight-path map (registration of YM-L1).
//!
//! A. Two-dimensional Z2 gauge law with weight prod_p (1 + tau sigma_p) on the 4x4 torus:
//!    exact enumeration of all 2^32 configurations, and an identity of integer polynomials
//!    in tau which says that the law of the eight coarse links is the same gauge law on the
//!    2x2 torus with tau^4.
//!
//! B. Four dimensions, SU(2): a Kantorovich bound for the influence matrix of the law of the
//!    block variables, from the chains of partners between marked links (the last links of
//!    the coarse paths) through the links off the paths, on the period-two cell. With
//!    c = beta/4: u = c a + c A u on the 56 classes off the paths, and
//!    t = c M_0 + c sum_k A_{l k} u_k at a marked class l; the row sums of the influence
//!    matrix of the level-one law are at most t (the registration stated t/(1 - t)).
//!
//! C. The same bound on the period-four cell, for the straight-path map with blocks of
//!    side four and two choices of the marked link (addendum to the registration).

use std::time::Instant;

struct Checks {
    passed: usize,
    failed: usize,
}

impl Checks {
    fn tag(&mut self, ok: bool) -> &'static str {
        if ok {
            self.passed += 1;
            "[pass]"
        } else {
            self.failed += 1;
            "[FAIL]"
        }
    }
}

// ---------------------------------------------------------------------------------------
// A. Two dimensions.
// ---------------------------------------------------------------------------------------

fn link2(x: usize, y: usize, mu: usize) -> usize {
    2 * ((x % 4) + 4 * (y % 4)) + mu
}

fn coarse_link2(x: usize, y: usize, mu: usize) -> usize {
    2 * ((x % 2) + 2 * (y % 2)) + mu
}

/// Product of integer polynomials (coefficient lists, lowest degree first).
fn multiply(a: &[i128], b: &[i128]) -> Vec<i128> {
    let mut out = vec![0i128; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
    out
}

fn part_a(checks: &mut Checks) {
    println!("## A. Two-dimensional Z2 law on the 4x4 torus: the law of the block variables");
    // Masks of the 16 plaquettes and of the 8 coarse links, as sets of fine links.
    let mut plaquette_masks = Vec::new();
    for y in 0..4 {
        for x in 0..4 {
            let mask = (1u32 << link2(x, y, 0)) | (1 << link2(x + 1, y, 1)) | (1 << link2(x, y + 1, 0)) | (1 << link2(x, y, 1));
            plaquette_masks.push(mask);
        }
    }
    let mut coarse_masks = vec![0u32; 8];
    for cy in 0..2 {
        for cx in 0..2 {
            coarse_masks[coarse_link2(cx, cy, 0)] = (1 << link2(2 * cx, 2 * cy, 0)) | (1 << link2(2 * cx + 1, 2 * cy, 0));
            coarse_masks[coarse_link2(cx, cy, 1)] = (1 << link2(2 * cx, 2 * cy, 1)) | (1 << link2(2 * cx, 2 * cy + 1, 1));
        }
    }
    // Parities contributed by the low and the high half of a configuration.
    let parities = |half: u32, shift: u32| -> (u16, u8) {
        let configuration = half << shift;
        let mut p = 0u16;
        for (i, &mask) in plaquette_masks.iter().enumerate() {
            p |= (((configuration & mask).count_ones() & 1) as u16) << i;
        }
        let mut c = 0u8;
        for (i, &mask) in coarse_masks.iter().enumerate() {
            c |= (((configuration & mask).count_ones() & 1) as u8) << i;
        }
        (p, c)
    };
    let low: Vec<(u16, u8)> = (0..65536u32).map(|h| parities(h, 0)).collect();
    let high: Vec<(u16, u8)> = (0..65536u32).map(|h| parities(h, 16)).collect();
    let mut counts = vec![[0u64; 17]; 256];
    for &(hp, hc) in &high {
        for &(lp, lc) in &low {
            counts[(hc ^ lc) as usize][(hp ^ lp).count_ones() as usize] += 1;
        }
    }
    let total: u64 = counts.iter().map(|row| row.iter().sum::<u64>()).sum();
    println!("  {} all 2^32 configurations enumerated ({total})", checks.tag(total == 1u64 << 32));
    // (1 + tau)^(16 - m) (1 - tau)^m.
    let mut basis: Vec<Vec<i128>> = Vec::new();
    for m in 0..=16usize {
        let mut p = vec![1i128];
        for _ in 0..(16 - m) {
            p = multiply(&p, &[1, 1]);
        }
        for _ in 0..m {
            p = multiply(&p, &[1, -1]);
        }
        basis.push(p);
    }
    let weight = |v: usize| -> Vec<i128> {
        let mut p = vec![0i128; 17];
        for m in 0..=16 {
            for (d, &coefficient) in basis[m].iter().enumerate() {
                p[d] += counts[v][m] as i128 * coefficient;
            }
        }
        p
    };
    // prod_P (1 + tau^4 sigma_P(V)) on the 2x2 coarse torus.
    let reference = |v: usize| -> Vec<i128> {
        let mut p = vec![1i128];
        for cy in 0..2 {
            for cx in 0..2 {
                let bits = [coarse_link2(cx, cy, 0), coarse_link2(cx + 1, cy, 1), coarse_link2(cx, cy + 1, 0), coarse_link2(cx, cy, 1)];
                let negative = bits.iter().filter(|&&b| (v >> b) & 1 == 1).count() % 2 == 1;
                p = multiply(&p, &[1, 0, 0, 0, if negative { -1 } else { 1 }]);
            }
        }
        p
    };
    let (w0, r0) = (weight(0), reference(0));
    let mut agree = 0;
    for v in 0..256 {
        if multiply(&weight(v), &r0) == multiply(&w0, &reference(v)) {
            agree += 1;
        }
    }
    println!(
        "  {} the weight of the block variables is proportional to prod_P (1 + tau^4 sigma_P) as a polynomial in tau, for {agree} of the 256 coarse configurations",
        checks.tag(agree == 256)
    );
    // A negative control: the same test against tau^2 and against tau^3 must fail.
    let wrong = |v: usize, power: usize| -> Vec<i128> {
        let mut p = vec![1i128];
        for cy in 0..2 {
            for cx in 0..2 {
                let bits = [coarse_link2(cx, cy, 0), coarse_link2(cx + 1, cy, 1), coarse_link2(cx, cy + 1, 0), coarse_link2(cx, cy, 1)];
                let negative = bits.iter().filter(|&&b| (v >> b) & 1 == 1).count() % 2 == 1;
                let mut factor = vec![0i128; power + 1];
                factor[0] = 1;
                factor[power] = if negative { -1 } else { 1 };
                p = multiply(&p, &factor);
            }
        }
        p
    };
    for power in [2usize, 3] {
        let failures = (0..256).filter(|&v| multiply(&weight(v), &wrong(0, power)) != multiply(&w0, &wrong(v, power))).count();
        println!("  {} control: with tau^{power} in place of tau^4 the identity fails ({failures} configurations)", checks.tag(failures > 0));
    }
    println!();
}

// ---------------------------------------------------------------------------------------
// B. Four dimensions.
// ---------------------------------------------------------------------------------------

const PLANES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

fn shift4(site: usize, direction: usize, steps: i64) -> usize {
    let mut c = [site & 1, (site >> 1) & 1, (site >> 2) & 1, (site >> 3) & 1];
    c[direction] = (c[direction] as i64 + steps).rem_euclid(2) as usize;
    c[0] + 2 * c[1] + 4 * c[2] + 8 * c[3]
}

/// Solves (I - c A) u = c a by elimination with partial pivoting.
fn solve(a_matrix: &[Vec<f64>], right: &[f64], c: f64) -> Vec<f64> {
    let n = right.len();
    let mut m: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            let mut row: Vec<f64> = (0..n).map(|j| if i == j { 1.0 } else { 0.0 } - c * a_matrix[i][j]).collect();
            row.push(c * right[i]);
            row
        })
        .collect();
    for column in 0..n {
        let pivot = (column..n).max_by(|&i, &j| m[i][column].abs().partial_cmp(&m[j][column].abs()).unwrap()).unwrap();
        m.swap(column, pivot);
        for i in 0..n {
            if i != column {
                let factor = m[i][column] / m[column][column];
                if factor != 0.0 {
                    for j in column..=n {
                        m[i][j] -= factor * m[column][j];
                    }
                }
            }
        }
    }
    (0..n).map(|i| m[i][n] / m[i][i]).collect()
}

fn part_b(checks: &mut Checks) {
    println!("## B. Four dimensions: a Kantorovich bound for the influence matrix of the level-one law");
    // The period-two cell: 16 site classes, 64 link classes, 18 partners each.
    let mut partners: Vec<Vec<usize>> = vec![Vec::new(); 64];
    for site in 0..16 {
        for &(a, b) in PLANES.iter() {
            let links = [4 * site + a, 4 * shift4(site, a, 1) + b, 4 * shift4(site, b, 1) + a, 4 * site + b];
            for &l in &links {
                for &m in &links {
                    if m != l {
                        partners[l].push(m);
                    }
                }
            }
        }
    }
    let symmetric = (0..64).all(|l| {
        partners[l].len() == 18
            && partners[l].iter().all(|&m| partners[m].iter().filter(|&&x| x == l).count() == partners[l].iter().filter(|&&x| x == m).count())
    });
    println!("  {} every link class has eighteen partners and the partner counts are symmetric", checks.tag(symmetric));
    // The coarse site class is 0. First links (0; nu) are set to the identity, the last
    // links (e_nu; nu) are marked.
    let fixed: Vec<usize> = (0..4).collect();
    let marked: Vec<usize> = (0..4).map(|nu| 4 * shift4(0, nu, 1) + nu).collect();
    let off_paths: Vec<usize> = (0..64).filter(|l| !fixed.contains(l) && !marked.contains(l)).collect();
    let index_of = |l: usize| off_paths.iter().position(|&k| k == l);
    let n = off_paths.len();
    let mut a_matrix = vec![vec![0.0f64; n]; n];
    let mut marked_partners = vec![0.0f64; n];
    for (i, &k) in off_paths.iter().enumerate() {
        for &p in &partners[k] {
            if let Some(j) = index_of(p) {
                a_matrix[i][j] += 1.0;
            } else if marked.contains(&p) {
                marked_partners[i] += 1.0;
            }
        }
    }
    let row_sums: Vec<f64> = a_matrix.iter().map(|row| row.iter().sum()).collect();
    let largest_row = row_sums.iter().cloned().fold(0.0, f64::max);
    let smallest_row = row_sums.iter().cloned().fold(18.0, f64::min);
    // Spectral radius of A (symmetric, non-negative) by power iteration on I + A.
    let mut v = vec![1.0f64; n];
    let mut radius = 0.0;
    for _ in 0..20000 {
        let mut w: Vec<f64> = (0..n).map(|i| v[i] + (0..n).map(|j| a_matrix[i][j] * v[j]).sum::<f64>()).collect();
        let norm = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        radius = norm / v.iter().map(|x| x * x).sum::<f64>().sqrt() - 1.0;
        for x in w.iter_mut() {
            *x /= norm;
        }
        v = w;
    }
    let m0: Vec<usize> = marked.iter().map(|&l| partners[l].iter().filter(|p| marked.contains(p)).count()).collect();
    let fixed_of_marked: Vec<usize> = marked.iter().map(|&l| partners[l].iter().filter(|p| fixed.contains(p)).count()).collect();
    println!(
        "  {} classes off the paths; partners of such a link inside that set: {smallest_row:.0} to {largest_row:.0}; spectral radius {radius:.4}; its marked partners: {:.0} to {:.0}",
        n,
        marked_partners.iter().cloned().fold(18.0, f64::min),
        marked_partners.iter().cloned().fold(0.0, f64::max)
    );
    println!(
        "  {} a marked link has {} marked partners, {} fixed and {} off the paths",
        checks.tag(m0.iter().all(|&x| x == 3) && fixed_of_marked.iter().all(|&x| x == 3)),
        m0[0],
        fixed_of_marked[0],
        18 - m0[0] - fixed_of_marked[0]
    );
    let t_of = |beta: f64| -> (f64, bool) {
        let c = beta / 4.0;
        let u = solve(&a_matrix, &marked_partners, c);
        let positive = u.iter().all(|&x| x >= 0.0) && c * radius < 1.0;
        let mut worst = 0.0f64;
        for (which, &l) in marked.iter().enumerate() {
            let mut t = c * m0[which] as f64;
            for &p in &partners[l] {
                if let Some(j) = index_of(p) {
                    t += c * u[j];
                }
            }
            worst = worst.max(t);
        }
        (worst, positive)
    };
    println!("  beta      c = beta/4   t           t/c        t/(1-t)     18 c");
    for beta in [0.001, 0.02, 0.05, 0.08, 0.1, 0.12, 0.15, 0.18, 0.2, 0.21, 0.22] {
        let (t, positive) = t_of(beta);
        let bound = if t < 1.0 { format!("{:.6}", t / (1.0 - t)) } else { "none".to_string() };
        println!(
            "  {beta:<8}  {:<11.6}  {t:<10.6}  {:<9.4}  {bound:<10}  {:.4}{}",
            beta / 4.0,
            t / (beta / 4.0),
            18.0 * beta / 4.0,
            if positive { "" } else { "  (series does not converge)" }
        );
    }
    let (t_small, _) = t_of(1.0e-6);
    println!("  {} t/c tends to the number of marked partners of a marked link as beta tends to 0 ({:.6})", checks.tag((t_small / 2.5e-7 - 3.0).abs() < 1.0e-4), t_small / 2.5e-7);
    // Thresholds by bisection: t = 1/2 (bound t/(1-t) = 1) and t = 1/3 (bound 1/2).
    for (label, level) in [("t = 1/2, where the bound t/(1-t) reaches 1", 0.5), ("t = 1/3, where the bound is 1/2", 1.0 / 3.0)] {
        let (mut lo, mut hi) = (0.0f64, 4.0 / radius * 0.999999);
        if t_of(hi).0 < level {
            println!("  {label}: not reached below beta = {hi:.6}, where the series stops converging");
            continue;
        }
        for _ in 0..80 {
            let mid = 0.5 * (lo + hi);
            if t_of(mid).0 < level {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        println!("  {label}: beta = {lo:.6} (xi = 18 c = {:.4})", 4.5 * lo);
    }
    println!("  convergence of the chain series: beta < 4 / (spectral radius) = {:.6}", 4.0 / radius);
    println!();
}

// ---------------------------------------------------------------------------------------
// C. The same bound for the straight-path map with blocks of side b (addendum).
// ---------------------------------------------------------------------------------------

/// The period-b cell with one coarse site class: partner lists and the kind of every link
/// class (0 off the paths, 1 set to the identity, 2 marked).
struct PathCell {
    partners: Vec<Vec<u32>>,
    kind: Vec<u8>,
}

fn build_cell(b: usize, marked_step: usize) -> PathCell {
    let sites = b.pow(4);
    let coordinates = |site: usize| [site % b, (site / b) % b, (site / (b * b)) % b, site / (b * b * b)];
    let shift = |site: usize, direction: usize| {
        let mut c = coordinates(site);
        c[direction] = (c[direction] + 1) % b;
        c[0] + b * (c[1] + b * (c[2] + b * c[3]))
    };
    let mut partners: Vec<Vec<u32>> = vec![Vec::with_capacity(18); 4 * sites];
    for site in 0..sites {
        for &(p, q) in PLANES.iter() {
            let links = [4 * site + p, 4 * shift(site, p) + q, 4 * shift(site, q) + p, 4 * site + q];
            for &l in &links {
                for &m in &links {
                    if m != l {
                        partners[l].push(m as u32);
                    }
                }
            }
        }
    }
    let mut kind = vec![0u8; 4 * sites];
    for site in 0..sites {
        let c = coordinates(site);
        for nu in 0..4 {
            if (0..4).all(|k| k == nu || c[k] == 0) {
                kind[4 * site + nu] = if c[nu] == marked_step { 2 } else { 1 };
            }
        }
    }
    PathCell { partners, kind }
}

/// t(beta) for the cell, and whether the iteration converged.
fn chain_bound(cell: &PathCell, beta: f64) -> (f64, bool) {
    let c = beta / 4.0;
    let n = cell.kind.len();
    let marked_partners: Vec<f64> = (0..n)
        .map(|k| cell.partners[k].iter().filter(|&&p| cell.kind[p as usize] == 2).count() as f64)
        .collect();
    let mut u = vec![0.0f64; n];
    let mut converged = false;
    for _ in 0..400000 {
        let mut change = 0.0f64;
        let mut next = vec![0.0f64; n];
        for k in 0..n {
            if cell.kind[k] == 0 {
                let mut sum = marked_partners[k];
                for &p in &cell.partners[k] {
                    if cell.kind[p as usize] == 0 {
                        sum += u[p as usize];
                    }
                }
                next[k] = c * sum;
                change = change.max((next[k] - u[k]).abs());
            }
        }
        u = next;
        if change < 1.0e-16 {
            converged = true;
            break;
        }
        if !change.is_finite() || change > 1.0e6 {
            break;
        }
    }
    let mut worst = 0.0f64;
    for l in 0..n {
        if cell.kind[l] == 2 {
            let mut t = 0.0;
            for &p in &cell.partners[l] {
                t += match cell.kind[p as usize] {
                    2 => c,
                    0 => c * u[p as usize],
                    _ => 0.0,
                };
            }
            worst = worst.max(t);
        }
    }
    (worst, converged)
}

fn part_c(checks: &mut Checks) {
    println!("## C. The same bound for blocks of side four (addendum)");
    let reference = build_cell(2, 1);
    let (t_reference, ok_reference) = chain_bound(&reference, 0.1);
    println!(
        "  {} the general routine reproduces part B at blocks of side two: t(0.1) = {t_reference:.6}",
        checks.tag(ok_reference && (t_reference - 0.097517).abs() < 1.0e-6)
    );
    for (label, marked_step) in [("last link of each path marked", 3usize), ("second link of each path marked", 1)] {
        let cell = build_cell(4, marked_step);
        let off = cell.kind.iter().filter(|&&k| k == 0).count();
        let marked: Vec<usize> = (0..cell.kind.len()).filter(|&l| cell.kind[l] == 2).collect();
        let m0 = marked.iter().map(|&l| cell.partners[l].iter().filter(|&&p| cell.kind[p as usize] == 2).count()).max().unwrap();
        println!("  blocks of side 4, {label}: {off} classes off the paths, {} marked, {} fixed; a marked link has at most {m0} marked partners", marked.len(), cell.kind.iter().filter(|&&k| k == 1).count());
        println!("    beta      t             t/c         t/(1-t)");
        for beta in [0.02, 0.05, 0.08, 0.1, 0.12, 0.15, 0.18, 0.2, 0.21, 0.22] {
            let (t, converged) = chain_bound(&cell, beta);
            let bound = if t < 1.0 { format!("{:.3e}", t / (1.0 - t)) } else { "none".to_string() };
            println!("    {beta:<8}  {t:<12.4e}  {:<10.4e}  {bound}{}", t / (beta / 4.0), if converged { "" } else { "  (not converged)" });
        }
        let (t_small, _) = chain_bound(&cell, 1.0e-4);
        println!("    t/c at beta = 0.0001: {:.6}", t_small / 2.5e-5);
        let (mut lo, mut hi) = (0.0f64, 0.26f64);
        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            let (t, converged) = chain_bound(&cell, mid);
            if converged && t < 0.5 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        println!("    largest beta with a converged series and t < 1/2: {lo:.4}");
    }
    println!();
}

fn main() {
    let start = Instant::now();
    let mut checks = Checks { passed: 0, failed: 0 };
    println!("YM-L1: the law of the block variables, two small computations");
    println!();
    part_a(&mut checks);
    part_b(&mut checks);
    part_c(&mut checks);
    println!("Summary: {} passed, {} failed; wall time {:.0} s", checks.passed, checks.failed, start.elapsed().as_secs_f64());
    if checks.failed > 0 {
        std::process::exit(1);
    }
}
