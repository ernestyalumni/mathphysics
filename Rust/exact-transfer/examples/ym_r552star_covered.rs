//! YM-R552star: thresholds of patch criteria that use only covered block families (boxes).
//!
//! Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552star/registration.md
//! Standard library only. One core.
//!
//! Modes
//!   --n1 [r ...]          floating-point threshold t*(r) for single cubes, plus the one-dimensional calibration
//!   --n2 R                floating-point threshold for the class of all boxes with sides at most R
//!
//! The conic program: maximize t over even, hyperoctahedrally invariant G with G_0 = 1, G-hat(0) = 0,
//! G-hat >= 0, G_delta >= 0 for max-norm at least 2, and T_I(G) - (t/|I|) 1 1^T >= 0 for the listed boxes I.

use std::collections::HashMap;

// ---------------------------------------------------------------------------------------------
// Offsets, orbits and symmetric sectors
// ---------------------------------------------------------------------------------------------

fn canonical(offset: [i32; 4]) -> [i32; 4] {
    let mut a = [offset[0].abs(), offset[1].abs(), offset[2].abs(), offset[3].abs()];
    a.sort_unstable_by(|x, y| y.cmp(x));
    a
}

fn permutations(dimension: usize) -> Vec<[usize; 4]> {
    let mut out = Vec::new();
    let mut p = [0usize, 1, 2, 3];
    fn go(p: &mut [usize; 4], k: usize, n: usize, out: &mut Vec<[usize; 4]>) {
        if k == n {
            out.push(*p);
            return;
        }
        for i in k..n {
            p.swap(k, i);
            go(p, k + 1, n, out);
            p.swap(k, i);
        }
    }
    go(&mut p, 0, dimension, &mut out);
    out
}

struct Orbits {
    dimension: usize,
    list: Vec<[i32; 4]>,
    multiplicity: Vec<f64>,
    index: HashMap<[i32; 4], usize>,
}

impl Orbits {
    /// All orbits of offsets in [-(range), range]^dimension, sorted; the zero offset has index 0.
    fn new(dimension: usize, range: i32) -> Orbits {
        let mut count: HashMap<[i32; 4], f64> = HashMap::new();
        let bound = |axis: usize| if axis < dimension { range } else { 0 };
        for a in -bound(0)..=bound(0) {
            for b in -bound(1)..=bound(1) {
                for c in -bound(2)..=bound(2) {
                    for d in -bound(3)..=bound(3) {
                        *count.entry(canonical([a, b, c, d])).or_insert(0.0) += 1.0;
                    }
                }
            }
        }
        let mut list: Vec<[i32; 4]> = count.keys().cloned().collect();
        list.sort();
        let multiplicity = list.iter().map(|o| count[o]).collect();
        let index = list.iter().enumerate().map(|(i, o)| (*o, i)).collect();
        Orbits { dimension, list, multiplicity, index }
    }

    fn near(&self, i: usize) -> bool {
        self.list[i][0] == 1
    }
}

/// Symmetric sector of a box: orbits of its points under reflections and exchanges of equal sides.
struct Sector {
    sides: [i32; 4],
    sizes: Vec<f64>,
    /// coefficient matrices, one per offset orbit: entry (o, o') = sqrt(|o|/|o'|) #{z' in o' : z' - z in orbit}
    matrices: Vec<Vec<f64>>,
}

fn fold_point(sides: &[i32; 4], z: &[i32; 4]) -> [i32; 4] {
    // sides are sorted in descending order, so equal sides are adjacent
    let mut f = [0i32; 4];
    for m in 0..4 {
        f[m] = z[m].min(sides[m] - 1 - z[m]);
    }
    let mut start = 0;
    while start < 4 {
        let mut end = start + 1;
        while end < 4 && sides[end] == sides[start] {
            end += 1;
        }
        f[start..end].sort_unstable();
        start = end;
    }
    f
}

fn box_points(sides: &[i32; 4]) -> Vec<[i32; 4]> {
    let mut v = Vec::new();
    for a in 0..sides[0] {
        for b in 0..sides[1] {
            for c in 0..sides[2] {
                for d in 0..sides[3] {
                    v.push([a, b, c, d]);
                }
            }
        }
    }
    v
}

fn sector(orbits: &Orbits, sides: [i32; 4]) -> Sector {
    let points = box_points(&sides);
    let mut index: HashMap<[i32; 4], usize> = HashMap::new();
    let mut representative = Vec::new();
    let mut sizes: Vec<f64> = Vec::new();
    let mut label = Vec::with_capacity(points.len());
    for z in &points {
        let key = fold_point(&sides, z);
        let id = *index.entry(key).or_insert_with(|| {
            representative.push(*z);
            sizes.push(0.0);
            sizes.len() - 1
        });
        sizes[id] += 1.0;
        label.push(id);
    }
    let m = sizes.len();
    let mut matrices = vec![vec![0.0; m * m]; orbits.list.len()];
    for (o, z) in representative.iter().enumerate() {
        for (j, w) in points.iter().enumerate() {
            let offset = canonical([w[0] - z[0], w[1] - z[1], w[2] - z[2], w[3] - z[3]]);
            let Some(&p) = orbits.index.get(&offset) else { continue };
            let q = label[j];
            matrices[p][o * m + q] += (sizes[o] / sizes[q]).sqrt();
        }
    }
    Sector { sides, sizes, matrices }
}

fn volume(sides: &[i32; 4]) -> f64 {
    sides.iter().map(|s| *s as f64).product()
}

// ---------------------------------------------------------------------------------------------
// Dense linear algebra
// ---------------------------------------------------------------------------------------------

fn cholesky(a: &[f64], n: usize) -> Option<Vec<f64>> {
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                if !(s > 0.0) {
                    return None;
                }
                l[i * n + i] = s.sqrt();
            } else {
                l[i * n + j] = s / l[j * n + j];
            }
        }
    }
    Some(l)
}

fn solve_lower(l: &[f64], n: usize, b: &mut [f64]) {
    for i in 0..n {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i * n + k] * b[k];
        }
        b[i] = s / l[i * n + i];
    }
}

fn solve_upper(l: &[f64], n: usize, b: &mut [f64]) {
    for i in (0..n).rev() {
        let mut s = b[i];
        for k in i + 1..n {
            s -= l[k * n + i] * b[k];
        }
        b[i] = s / l[i * n + i];
    }
}

/// L^{-1} A L^{-T} for symmetric A.
fn congruence(l: &[f64], n: usize, a: &[f64]) -> Vec<f64> {
    // rows of `x` hold the columns of L^{-1} A
    let mut x = vec![0.0; n * n];
    for c in 0..n {
        let row = &mut x[c * n..(c + 1) * n];
        for i in 0..n {
            row[i] = a[i * n + c];
        }
        solve_lower(l, n, row);
    }
    // x^T = L^{-1} A, so A L^{-T} = x; solve L y = (row i of L^{-1}A as a column)
    let mut y = vec![0.0; n * n];
    for i in 0..n {
        let row = &mut y[i * n..(i + 1) * n];
        for c in 0..n {
            row[c] = x[c * n + i];
        }
        solve_lower(l, n, row);
    }
    y
}

// ---------------------------------------------------------------------------------------------
// The conic program
// ---------------------------------------------------------------------------------------------

struct Program {
    orbits: Orbits,
    /// coefficients of the linear functional set to zero (the multiplicities when there is no slack)
    target: Vec<f64>,
    /// orbit index of the axis neighbor, eliminated by G-hat(0) = 0
    axis: usize,
    /// orbit indices of the free variables; the last unknown is t
    free: Vec<usize>,
    /// linear constraints c + row . y >= 0 over the free variables (t does not enter)
    rows: Vec<Vec<f64>>,
    constants: Vec<f64>,
    angles: Vec<[f64; 4]>,
    sectors: Vec<Sector>,
}

/// Average over coordinate permutations of the product of cosines, for each orbit.
fn symbol_row(orbits: &Orbits, perms: &[[usize; 4]], k: &[f64; 4]) -> Vec<f64> {
    let range = orbits.list.last().unwrap()[0].max(1) as usize;
    let mut table = vec![vec![1.0; range + 1]; 4];
    for m in 0..4 {
        for j in 0..=range {
            table[m][j] = (j as f64 * k[m]).cos();
        }
    }
    orbits
        .list
        .iter()
        .map(|o| {
            let mut s = 0.0;
            for p in perms {
                let mut q = 1.0;
                for m in 0..orbits.dimension {
                    q *= table[p[m]][o[m] as usize];
                }
                s += q;
            }
            s / perms.len() as f64
        })
        .collect()
}

impl Program {
    fn new(dimension: usize, side: i32, grid: usize) -> Program {
        Program::with_range(dimension, side - 1, grid, 0.0)
    }

    /// Offsets in [-range, range]^dimension. `slack` replaces the target sum_delta G_delta by
    /// sum_near G_delta + (1 - slack) sum_far G_delta, which leaves room in every far coefficient of the dual.
    /// `grid` = 0 omits the angle grid and the second-order condition (atoms are then added by the caller).
    fn with_range(dimension: usize, range: i32, grid: usize, slack: f64) -> Program {
        let orbits = Orbits::new(dimension, range);
        let target: Vec<f64> = (0..orbits.list.len())
            .map(|i| if orbits.list[i][0] >= 2 { (1.0 - slack) * orbits.multiplicity[i] } else { orbits.multiplicity[i] })
            .collect();
        let axis = orbits.index[&[1, 0, 0, 0]];
        let n = orbits.list.len();
        let free: Vec<usize> = (1..n).filter(|i| *i != axis).collect();
        let perms = permutations(dimension);
        let mut program = Program {
            target,
            axis,
            free,
            rows: Vec::new(),
            constants: Vec::new(),
            angles: Vec::new(),
            sectors: Vec::new(),
            orbits,
        };
        // (F2)
        for (a, o) in program.free.clone().iter().enumerate() {
            if !program.orbits.near(*o) {
                let mut row = vec![0.0; program.free.len()];
                row[a] = 1.0;
                program.rows.push(row);
                program.constants.push(0.0);
                program.angles.push([f64::NAN; 4]);
            }
        }
        // second-order condition at k = 0: - sum_delta delta_1^2 G_delta >= 0
        let full: Vec<f64> = (0..n)
            .map(|i| {
                let o = program.orbits.list[i];
                let square: i32 = o.iter().map(|x| x * x).sum();
                -program.orbits.multiplicity[i] * square as f64 / dimension as f64
            })
            .collect();
        if grid == 0 {
            return program;
        }
        program.push_functional(&full, 0.0, [0.0; 4]);
        // (F1) on a grid of angles pi j / grid
        let g = grid as i32;
        let bound = |axis: usize| if axis < dimension { g } else { 0 };
        for a in 0..=bound(0) {
            for b in 0..=bound(1).min(a) {
                for c in 0..=bound(2).min(b) {
                    for d in 0..=bound(3).min(c) {
                        if a == 0 {
                            continue;
                        }
                        let unit = std::f64::consts::PI / grid as f64;
                        let k = [a as f64 * unit, b as f64 * unit, c as f64 * unit, d as f64 * unit];
                        let row = symbol_row(&program.orbits, &perms, &k);
                        let full: Vec<f64> = (0..n).map(|i| row[i] * program.orbits.multiplicity[i]).collect();
                        program.push_functional(&full, 1.0, k);
                    }
                }
            }
        }
        program
    }

    /// Add the constraint constant + sum_{o != 0} full_o G_o >= 0, eliminating the axis value.
    fn push_functional(&mut self, full: &[f64], constant: f64, k: [f64; 4]) {
        let ratio = full[self.axis] / self.target[self.axis];
        let row: Vec<f64> = self.free.iter().map(|o| full[*o] - ratio * self.target[*o]).collect();
        self.rows.push(row);
        self.constants.push(constant - ratio);
        self.angles.push(k);
    }

    fn add_box(&mut self, sides: [i32; 4]) {
        let s = sector(&self.orbits, sides);
        self.sectors.push(s);
    }

    /// Full coefficient vector G (indexed by orbit) from the free variables.
    fn expand(&self, y: &[f64]) -> Vec<f64> {
        let mut g = vec![0.0; self.orbits.list.len()];
        g[0] = 1.0;
        let mut s = 1.0;
        for (a, o) in self.free.iter().enumerate() {
            g[*o] = y[a];
            s += y[a] * self.target[*o];
        }
        g[self.axis] = -s / self.target[self.axis];
        g
    }
}

/// gamma of one box: |I| / (1^T T^{-1} 1), computed in the symmetric sector.
fn gamma_box(sec: &Sector, g: &[f64]) -> f64 {
    let m = sec.sizes.len();
    let mut s = vec![0.0; m * m];
    for (p, a) in sec.matrices.iter().enumerate() {
        if g[p] != 0.0 {
            for i in 0..m * m {
                s[i] += g[p] * a[i];
            }
        }
    }
    match cholesky(&s, m) {
        None => 0.0,
        Some(l) => {
            let mut v: Vec<f64> = sec.sizes.iter().map(|x| x.sqrt()).collect();
            solve_lower(&l, m, &mut v);
            volume(&sec.sides) / v.iter().map(|x| x * x).sum::<f64>()
        }
    }
}

struct Solution {
    t: f64,
    gap: f64,
    g: Vec<f64>,
    /// multipliers of the linear rows and of each box
    row_multipliers: Vec<f64>,
    box_multipliers: Vec<Vec<f64>>,
}

struct SectorData {
    m: usize,
    constant: Vec<f64>,
    derivative: Vec<Vec<f64>>,
}

/// Log-barrier path following for: maximize t.
fn solve(program: &Program, target_gap: f64, start: Option<(Vec<f64>, f64)>, verbose: bool) -> Solution {
    let n = program.free.len() + 1;
    let k = program.rows.len();
    // sector data after eliminating the axis variable: S(y) = S0 + sum y_a S_a, last unknown t
    let m_axis = program.target[program.axis];
    let mut data = Vec::new();
    for sec in &program.sectors {
        let m = sec.sizes.len();
        let mut constant = sec.matrices[0].clone();
        let axis = &sec.matrices[program.axis];
        for i in 0..m * m {
            constant[i] -= axis[i] / m_axis;
        }
        let mut derivative = Vec::with_capacity(n);
        for o in &program.free {
            let ratio = program.target[*o] / m_axis;
            derivative.push((0..m * m).map(|i| sec.matrices[*o][i] - ratio * axis[i]).collect::<Vec<f64>>());
        }
        let vol = volume(&sec.sides);
        let mut last = vec![0.0; m * m];
        for i in 0..m {
            for j in 0..m {
                last[i * m + j] = -(sec.sizes[i] * sec.sizes[j]).sqrt() / vol;
            }
        }
        derivative.push(last);
        data.push(SectorData { m, constant, derivative });
    }
    let mut y = match start {
        Some((x, t)) => {
            let mut v = x;
            v.push(t);
            v
        }
        None => {
            // adjacent values uniform, far values small
            let far: f64 = (0..program.orbits.list.len())
                .filter(|i| *i > 0 && !program.orbits.near(*i))
                .map(|i| program.orbits.multiplicity[i])
                .sum();
            let near: f64 =
                (0..program.orbits.list.len()).filter(|i| program.orbits.near(*i)).map(|i| program.orbits.multiplicity[i]).sum();
            // small enough for the second-order condition at every range used (0.05 fails at range 7)
            let eta = 0.005 / far.max(1.0);
            let adjacent = -(1.0 + eta * far) / near;
            let mut v: Vec<f64> =
                program.free.iter().map(|o| if program.orbits.near(*o) { adjacent } else { eta }).collect();
            v.push(0.0);
            v
        }
    };
    let evaluate = |y: &[f64]| -> Option<(Vec<f64>, Vec<Vec<f64>>)> {
        let mut values = Vec::with_capacity(k);
        for (row, c) in program.rows.iter().zip(&program.constants) {
            let mut s = *c;
            for a in 0..n - 1 {
                s += row[a] * y[a];
            }
            if !(s > 0.0) {
                return None;
            }
            values.push(s);
        }
        let mut factors = Vec::new();
        for d in &data {
            let mut s = d.constant.clone();
            for a in 0..n {
                let c = y[a];
                if c != 0.0 {
                    for (x, z) in s.iter_mut().zip(&d.derivative[a]) {
                        *x += c * z;
                    }
                }
            }
            factors.push(cholesky(&s, d.m)?);
        }
        Some((values, factors))
    };
    let barrier = |s: f64, y: &[f64], e: &(Vec<f64>, Vec<Vec<f64>>)| -> f64 {
        let mut f = -s * y[n - 1];
        for v in &e.0 {
            f -= v.ln();
        }
        for (l, d) in e.1.iter().zip(&data) {
            for i in 0..d.m {
                f -= 2.0 * l[i * d.m + i].ln();
            }
        }
        f
    };
    let nu = k as f64 + data.iter().map(|d| d.m as f64).sum::<f64>();
    let mut s = 1.0;
    let mut state = evaluate(&y).expect("starting point is not interior");
    let mut total = 0;
    loop {
        for _ in 0..60 {
            total += 1;
            let mut gradient = vec![0.0; n];
            let mut hessian = vec![0.0; n * n];
            gradient[n - 1] = -s;
            for (row, v) in program.rows.iter().zip(&state.0) {
                let w = 1.0 / v;
                let scaled: Vec<f64> = row.iter().map(|x| x * w).collect();
                for a in 0..n - 1 {
                    let r = scaled[a];
                    if r == 0.0 {
                        continue;
                    }
                    gradient[a] -= r;
                    let target = &mut hessian[a * n..a * n + a + 1];
                    for (h, x) in target.iter_mut().zip(&scaled) {
                        *h += r * x;
                    }
                }
            }
            for (l, d) in state.1.iter().zip(&data) {
                let images: Vec<Vec<f64>> = d.derivative.iter().map(|a| congruence(l, d.m, a)).collect();
                for a in 0..n {
                    let mut trace = 0.0;
                    for i in 0..d.m {
                        trace += images[a][i * d.m + i];
                    }
                    gradient[a] -= trace;
                    for b in 0..=a {
                        let mut h = 0.0;
                        for (x, z) in images[a].iter().zip(&images[b]) {
                            h += x * z;
                        }
                        hessian[a * n + b] += h;
                    }
                }
            }
            for a in 0..n {
                for b in 0..a {
                    hessian[b * n + a] = hessian[a * n + b];
                }
            }
            let mut ridge = 0.0;
            let l = loop {
                let mut h = hessian.clone();
                for a in 0..n {
                    h[a * n + a] *= 1.0 + ridge;
                }
                if let Some(l) = cholesky(&h, n) {
                    break l;
                }
                ridge = if ridge == 0.0 { 1e-14 } else { ridge * 10.0 };
            };
            let mut step: Vec<f64> = gradient.iter().map(|x| -x).collect();
            solve_lower(&l, n, &mut step);
            let decrement: f64 = step.iter().map(|x| x * x).sum();
            solve_upper(&l, n, &mut step);
            if decrement < 1e-6 {
                break;
            }
            let f0 = barrier(s, &y, &state);
            let mut h = if decrement > 0.25 { 1.0 } else { 1.0 };
            let mut moved = false;
            for _ in 0..60 {
                let trial: Vec<f64> = y.iter().zip(&step).map(|(a, b)| a + h * b).collect();
                if let Some(e) = evaluate(&trial) {
                    if barrier(s, &trial, &e) <= f0 - 0.1 * h * decrement + 1e-9 * f0.abs() {
                        y = trial;
                        state = e;
                        moved = true;
                        break;
                    }
                }
                h *= 0.5;
            }
            if !moved {
                break;
            }
        }
        if verbose {
            println!("    s {:.1e}  t {:.8}  gap bound {:.1e}  newton steps {}", s, y[n - 1], nu / s, total);
        }
        if nu / s < target_gap {
            break;
        }
        s *= 6.0;
    }
    let t = y[n - 1];
    let row_multipliers = state.0.iter().map(|v| 1.0 / (s * v)).collect();
    let mut box_multipliers = Vec::new();
    for (l, d) in state.1.iter().zip(&data) {
        let mut inverse = vec![0.0; d.m * d.m];
        for c in 0..d.m {
            let mut e = vec![0.0; d.m];
            e[c] = 1.0 / s;
            solve_lower(l, d.m, &mut e);
            solve_upper(l, d.m, &mut e);
            for i in 0..d.m {
                inverse[i * d.m + c] = e[i];
            }
        }
        box_multipliers.push(inverse);
    }
    let g = program.expand(&y[..n - 1]);
    Solution { t, gap: nu / s, g, row_multipliers, box_multipliers }
}

/// Smallest value of the symbol of G on a finer grid (diagnostic for the grid relaxation).
fn finest_minimum(orbits: &Orbits, g: &[f64], grid: usize) -> (f64, [f64; 4]) {
    let perms = permutations(orbits.dimension);
    let unit = std::f64::consts::PI / grid as f64;
    let mut best = (f64::INFINITY, [0.0; 4]);
    let bound = |axis: usize| if axis < orbits.dimension { grid } else { 0 };
    for a in 0..=bound(0) {
        for b in 0..=bound(1).min(a) {
            for c in 0..=bound(2).min(b) {
                for d in 0..=bound(3).min(c) {
                    let k = [a as f64 * unit, b as f64 * unit, c as f64 * unit, d as f64 * unit];
                    let row = symbol_row(orbits, &perms, &k);
                    let v: f64 = (0..g.len()).map(|i| row[i] * orbits.multiplicity[i] * g[i]).sum();
                    if v < best.0 {
                        best = (v, k);
                    }
                }
            }
        }
    }
    best
}

fn report(program: &Program, solution: &Solution, fine: usize) {
    let (low, at) = finest_minimum(&program.orbits, &solution.g, fine);
    println!("  t* (grid relaxation) = {:.6}, duality gap bound {:.1e}", solution.t, solution.gap);
    println!("  min of G-hat on the grid pi/{}: {:.3e} at angles/pi {:.3?}", fine, low, at.map(|x| x / std::f64::consts::PI));
    println!("  G on orbits (|G| > 1e-4):");
    for (i, o) in program.orbits.list.iter().enumerate() {
        if solution.g[i].abs() > 1e-4 {
            println!("    {:?} mult {:4}  {:+.6}", o, program.orbits.multiplicity[i], solution.g[i]);
        }
    }
    println!("  atoms of the positive measure (mass > 1e-4), angles/pi:");
    let mut atoms: Vec<(f64, [f64; 4])> = Vec::new();
    for (i, w) in solution.row_multipliers.iter().enumerate() {
        if !program.angles[i][0].is_nan() && *w > 1e-4 {
            atoms.push((*w, program.angles[i]));
        }
    }
    atoms.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
    for (w, k) in atoms.iter().take(16) {
        println!("    {:.5}  {:.3?}  cos {:.3?}", w, k.map(|x| x / std::f64::consts::PI), k.map(|x| x.cos()));
    }
    for (sec, m) in program.sectors.iter().zip(&solution.box_multipliers) {
        let trace: f64 = (0..sec.sizes.len()).map(|i| m[i * sec.sizes.len() + i]).sum();
        println!("  box {:?}: sector dimension {}, multiplier trace {:.5}", sec.sides, sec.sizes.len(), trace);
        print_leading_weights(sec, m);
    }
}

/// Leading eigenvectors of a box multiplier, as weights on the points of the box.
fn print_leading_weights(sec: &Sector, multiplier: &[f64]) {
    let m = sec.sizes.len();
    let mut a = multiplier.to_vec();
    let mut keys: Vec<Vec<i32>> = vec![Vec::new(); m];
    let mut seen: HashMap<[i32; 4], usize> = HashMap::new();
    for z in box_points(&sec.sides) {
        let f = fold_point(&sec.sides, &z);
        let next = seen.len();
        let id = *seen.entry(f).or_insert(next);
        keys[id] = f.to_vec();
    }
    for rank in 0..3.min(m) {
        let mut v = vec![1.0; m];
        let mut value = 0.0;
        for _ in 0..4000 {
            let mut w = vec![0.0; m];
            for i in 0..m {
                for j in 0..m {
                    w[i] += a[i * m + j] * v[j];
                }
            }
            value = w.iter().map(|x| x * x).sum::<f64>().sqrt();
            if value < 1e-14 {
                break;
            }
            v = w.iter().map(|x| x / value).collect();
        }
        println!("    eigenvalue {} of the multiplier: {:.6}", rank + 1, value);
        if value > 1e-4 {
            let weights: Vec<f64> = v.iter().zip(&sec.sizes).map(|(x, s)| x / s.sqrt()).collect();
            let top = weights.iter().cloned().fold(0.0f64, |p, q| if q.abs() > p.abs() { q } else { p });
            for (k, w) in keys.iter().zip(&weights) {
                print!(" {:?}:{:.4}", k, w / top);
            }
            println!();
        }
        for i in 0..m {
            for j in 0..m {
                a[i * m + j] -= value * v[i] * v[j];
            }
        }
    }
}

fn run_n1(sides: &[i32]) {
    println!("N1 calibration, dimension 1: t*(r) against 6/((r+1)(r+2))");
    for r in 2..=6 {
        let mut p = Program::new(1, r, 24);
        p.add_box([r, 1, 1, 1]);
        let s = solve(&p, 1e-7, None, false);
        println!("  r {}  t* {:.7}  exact {:.7}", r, s.t, 6.0 / ((r + 1) as f64 * (r + 2) as f64));
    }
    for &r in sides {
        let grid = if r <= 7 { 12 } else { 16 };
        println!("N1 cube r = {} (dimension 4, angle grid pi/{})", r, grid);
        let mut p = Program::new(4, r, grid);
        p.add_box([r, r, r, r]);
        let s = solve(&p, 1e-6, None, false);
        report(&p, &s, 24);
    }
}

/// Coordinate descent of G-hat in the angles from a starting point.
fn local_minimum(orbits: &Orbits, perms: &[[usize; 4]], g: &[f64], start: [f64; 4]) -> (f64, [f64; 4]) {
    let value = |k: &[f64; 4]| -> f64 {
        let row = symbol_row(orbits, perms, k);
        (0..g.len()).map(|i| row[i] * orbits.multiplicity[i] * g[i]).sum()
    };
    let mut k = start;
    let mut v = value(&k);
    let mut h = 0.1;
    while h > 1e-5 {
        let mut improved = false;
        for m in 0..orbits.dimension {
            for s in [-1.0, 1.0] {
                let mut q = k;
                q[m] = (q[m] + s * h).clamp(0.0, std::f64::consts::PI);
                let w = value(&q);
                if w < v - 1e-14 {
                    v = w;
                    k = q;
                    improved = true;
                }
            }
        }
        if !improved {
            h *= 0.5;
        }
    }
    (v, k)
}

/// Single cube with angles added at the minima of G-hat until G-hat >= -tolerance.
fn run_refine(sides: [i32; 4], slack: f64, range: i32) {
    println!("N1 refinement, box {:?}, far slack {}, offsets of max-norm at most {}", sides, slack, range);
    let mut p = Program::with_range(4, range, 12, slack);
    p.add_box(sides);
    let perms = permutations(4);
    for round in 0..14 {
        let s = solve(&p, 1e-6, None, false);
        let unit = std::f64::consts::PI / 12.0;
        let mut found: Vec<(f64, [f64; 4])> = Vec::new();
        for a in 0..=12 {
            for b in 0..=a {
                for c in 0..=b {
                    for d in 0..=c {
                        let k = [a as f64 * unit, b as f64 * unit, c as f64 * unit, d as f64 * unit];
                        let row = symbol_row(&p.orbits, &perms, &k);
                        let v: f64 = (0..s.g.len()).map(|i| row[i] * p.orbits.multiplicity[i] * s.g[i]).sum();
                        if v < 0.02 && a > 0 {
                            let (low, mut at) = local_minimum(&p.orbits, &perms, &s.g, k);
                            at.sort_by(|x, y| y.partial_cmp(x).unwrap());
                            let new = at[0] > 1e-2
                                && found.iter().all(|(_, q)| (0..4).map(|m| (q[m] - at[m]).abs()).fold(0.0, f64::max) > 1e-3);
                            if low < -1e-7 && new {
                                found.push((low, at));
                            }
                        }
                    }
                }
            }
        }
        found.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        println!("  round {}: t = {:.7}, rows {}, violated minima {}, lowest {:.2e}", round, s.t, p.rows.len(), found.len(), found.first().map(|x| x.0).unwrap_or(0.0));
        if found.is_empty() || round == 13 {
            report(&p, &s, 24);
            break;
        }
        for (_, k) in &found {
            let row = symbol_row(&p.orbits, &perms, k);
            let full: Vec<f64> = (0..row.len()).map(|i| row[i] * p.orbits.multiplicity[i]).collect();
            p.push_functional(&full, 1.0, *k);
        }
    }
}

fn all_boxes(limit: i32) -> Vec<[i32; 4]> {
    let mut v = Vec::new();
    for a in 1..=limit {
        for b in 1..=a {
            for c in 1..=b {
                for d in 1..=c {
                    v.push([a, b, c, d]);
                }
            }
        }
    }
    v
}

fn run_n2(limit: i32) {
    let grid = if limit <= 7 { 12 } else { 16 };
    println!("N2 all boxes with sides at most {} (angle grid pi/{})", limit, grid);
    let mut p = Program::new(4, limit, grid);
    p.add_box([limit; 4]);
    let boxes = all_boxes(limit);
    for round in 0..12 {
        let s = solve(&p, 1e-6, None, false);
        let mut worst: Vec<(f64, [i32; 4])> = Vec::new();
        for b in &boxes {
            let sec = sector(&p.orbits, *b);
            let gamma = gamma_box(&sec, &s.g);
            if gamma < s.t - 1e-5 {
                worst.push((gamma, *b));
            }
        }
        worst.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        println!("  round {}: {} boxes used, t = {:.6}, violated {}: {:?}", round, p.sectors.len(), s.t, worst.len(), worst.iter().take(4).collect::<Vec<_>>());
        if worst.is_empty() {
            report(&p, &s, 24);
            break;
        }
        for (_, b) in worst.iter().take(3) {
            p.add_box(*b);
        }
    }
}

/// Threshold of one cube when (F1) is used only at the given atoms (a valid, weaker certificate class).
fn run_atoms(side: i32, slack: f64, atoms: &[[f64; 4]]) {
    println!("atoms: cube r = {}, far slack {}, cosines {:?}", side, slack, atoms);
    let mut p = Program::with_range(4, side - 1, 0, slack);
    p.add_box([side; 4]);
    let perms = permutations(4);
    for c in atoms {
        let k = c.map(|x| x.acos());
        let row = symbol_row(&p.orbits, &perms, &k);
        let full: Vec<f64> = (0..row.len()).map(|i| row[i] * p.orbits.multiplicity[i]).collect();
        p.push_functional(&full, 1.0, k);
    }
    let s = solve(&p, 1e-7, None, false);
    println!("  threshold {:.7}", s.t);
    for (i, w) in s.row_multipliers.iter().enumerate() {
        if !p.angles[i][0].is_nan() {
            println!("    mass {:.7} at cosines {:.4?}", w, p.angles[i].map(|x| x.cos()));
        }
    }
    let trace: f64 = {
        let m = p.sectors[0].sizes.len();
        (0..m).map(|i| s.box_multipliers[0][i * m + i]).sum()
    };
    println!("    multiplier trace {:.7}", trace);
    print_leading_weights(&p.sectors[0], &s.box_multipliers[0]);
}

/// The axis adversary of YM-R552opt on the given orbits.
fn axis_values(orbits: &Orbits) -> Vec<f64> {
    orbits
        .list
        .iter()
        .map(|o| match *o {
            [0, 0, 0, 0] => 1.0,
            [1, 0, 0, 0] => 0.25,
            [1, 1, 1, 0] | [1, 1, 1, 1] => -1.0 / 16.0,
            _ => 0.0,
        })
        .collect()
}

/// Scan of box shapes: gamma for the axis adversary, then the best adversary with offsets of max-norm at most 2.
fn run_shapes(max_volume: i32, max_side: i32) {
    println!("shapes with at most {} blocks and sides at most {}", max_volume, max_side);
    let near = Orbits::new(4, 1);
    let axis = axis_values(&near);
    let mut shapes: Vec<(i32, [i32; 4])> = all_boxes(max_side)
        .into_iter()
        .map(|b| (b.iter().product::<i32>(), b))
        .filter(|(v, _)| *v <= max_volume)
        .collect();
    shapes.sort();
    let mut excluded = 0;
    for (v, b) in &shapes {
        let gamma = gamma_box(&sector(&near, *b), &axis);
        if gamma < 1.0 {
            excluded += 1;
            let mut p = Program::with_range(4, 2, 12, 0.0);
            p.add_box(*b);
            let s = solve(&p, 1e-5, None, false);
            println!("  {:?} blocks {:5}  gamma(axis) {:.6}  best adversary of range 2: {:.6}{}", b, v, gamma, s.t, if s.t < 1.0 { "  < 1" } else { "" });
        }
    }
    println!("  {} shapes, {} with gamma(axis) < 1", shapes.len(), excluded);
}

/// N3: threshold of the class of all shapes with at most N blocks (offsets of max-norm at most `range`).
fn run_class(max_blocks: i32, range: i32) {
    let shapes: Vec<[i32; 4]> = all_boxes(44)
        .into_iter()
        .filter(|b| b.iter().product::<i32>() <= max_blocks && b.iter().product::<i32>() > 1)
        .collect();
    let mut p = Program::with_range(4, range, 12, 0.0);
    let near = Orbits::new(4, 1);
    let axis = axis_values(&near);
    // start from the shape that is worst for the axis adversary
    let mut worst = shapes[0];
    let mut low = f64::INFINITY;
    for b in &shapes {
        let g = gamma_box(&sector(&near, *b), &axis);
        if g < low {
            low = g;
            worst = *b;
        }
    }
    p.add_box(worst);
    for _ in 0..20 {
        let s = solve(&p, 1e-5, None, false);
        let mut violated: Vec<(f64, [i32; 4])> = shapes
            .iter()
            .filter(|b| b[3] >= 3 && b[2] >= 3)
            .map(|b| (gamma_box(&sector(&p.orbits, *b), &s.g), *b))
            .filter(|(g, _)| *g < s.t - 1e-4)
            .collect();
        violated.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        if violated.is_empty() {
            let used: Vec<([i32; 4], f64)> = p
                .sectors
                .iter()
                .zip(&s.box_multipliers)
                .map(|(sec, m)| (sec.sides, (0..sec.sizes.len()).map(|i| m[i * sec.sizes.len() + i]).sum::<f64>()))
                .filter(|(_, t)| *t > 1e-3)
                .collect();
            println!("  at most {} blocks: t = {:.6}{}  active shapes {:.4?}", max_blocks, s.t, if s.t < 1.0 { "  < 1" } else { "" }, used);
            return;
        }
        for (_, b) in violated.iter().take(2) {
            p.add_box(*b);
        }
    }
    println!("  at most {} blocks: not converged", max_blocks);
}

fn main() {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    match arguments.first().map(|s| s.as_str()) {
        Some("--n1") => {
            let sides: Vec<i32> = arguments[1..].iter().map(|s| s.parse().unwrap()).collect();
            run_n1(&sides);
        }
        Some("--n2") => run_n2(arguments[1].parse().unwrap()),
        Some("--refine") => {
            // --refine slack r        (cube) or --refine slack r1 r2 r3 r4 (sides in descending order)
            let v: Vec<i32> = arguments[2..].iter().map(|s| s.parse().unwrap()).collect();
            let sides = if v.len() == 1 { [v[0]; 4] } else { [v[0], v[1], v[2], v[3]] };
            run_refine(sides, arguments[1].parse().unwrap(), sides[0] - 1);
        }
        Some("--refine2") => {
            // as --refine for a cube, with offsets of max-norm at most 2 (the dual is then checked exactly elsewhere)
            let r: i32 = arguments[2].parse().unwrap();
            run_refine([r; 4], arguments[1].parse().unwrap(), 2);
        }
        Some("--shapes") => run_shapes(arguments[1].parse().unwrap(), arguments[2].parse().unwrap()),
        Some("--class") => {
            for n in &arguments[1..] {
                run_class(n.parse().unwrap(), 2);
            }
        }
        Some("--curve") => {
            // best adversary with offsets of max-norm at most 2 for each cube (a lower bound for t*, up to the grid)
            for s in &arguments[1..] {
                let r: i32 = s.parse().unwrap();
                let mut p = Program::with_range(4, 2, 16, 0.0);
                p.add_box([r; 4]);
                let t = solve(&p, 1e-6, None, false).t;
                println!("  cube {:2}: {:.6}  (r+1)^2 t = {:.3}", r, t, ((r + 1) * (r + 1)) as f64 * t);
            }
        }
        Some("--atoms") => {
            // --atoms r slack p:c ... q:a ...   (p: cosines (-1,-1,c,c); q: cosines (-a,-a,-a,-a))
            let mut atoms = Vec::new();
            for s in &arguments[3..] {
                let x: f64 = s[2..].parse().unwrap();
                atoms.push(if s.starts_with("p:") { [-1.0, -1.0, x, x] } else { [-x; 4] });
            }
            run_atoms(arguments[1].parse().unwrap(), arguments[2].parse().unwrap(), &atoms);
        }
        _ => eprintln!("modes: --n1 [r ...] | --n2 R | --refine slack r | --refine slack r1 r2 r3 r4 | --refine2 slack r | --shapes V R | --atoms r slack p:c ... q:a ..."),
    }
}
