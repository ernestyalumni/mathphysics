//! YM-GLUE1 checks: slabs of short period, direct block influences with pinned exterior, and a Gaussian test of the block criterion.
//! Usage:
//!   ym_glue1 slab <P> <L> <beta> <therm> <meas> <every> <seed>
//!   ym_glue1 box <n> <flat|haar> <beta> <therm> <meas> <seed>
//!   ym_glue1 gauss
//! Definitions, predictions and decision rules: ledger/evidence/YM-GLUE1/registration.md. Monte Carlo output is computed, not certified.
use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{haar, heat_bath, overrelax, Quaternion};

const D: usize = 4;

fn comps(q: Quaternion) -> [f64; 4] {
    q.a
}

/// A rectangular array of sites with forward and backward neighbors (usize::MAX outside an open box).
struct Grid {
    sides: [usize; D],
    fwd: Vec<[usize; D]>,
    bwd: Vec<[usize; D]>,
}

impl Grid {
    fn new(sides: [usize; D], periodic: bool) -> Self {
        let count: usize = sides.iter().product();
        let (mut fwd, mut bwd) = (vec![[usize::MAX; D]; count], vec![[usize::MAX; D]; count]);
        for s in 0..count {
            let x = Self::coordinates_of(&sides, s);
            for mu in 0..D {
                let mut y = x;
                if periodic || x[mu] + 1 < sides[mu] {
                    y[mu] = (x[mu] + 1) % sides[mu];
                    fwd[s][mu] = Self::index_of(&sides, y);
                }
                if periodic || x[mu] > 0 {
                    y[mu] = (x[mu] + sides[mu] - 1) % sides[mu];
                    bwd[s][mu] = Self::index_of(&sides, y);
                }
            }
        }
        Grid { sides, fwd, bwd }
    }
    fn coordinates_of(sides: &[usize; D], mut s: usize) -> [usize; D] {
        let mut x = [0; D];
        for mu in 0..D {
            x[mu] = s % sides[mu];
            s /= sides[mu];
        }
        x
    }
    fn index_of(sides: &[usize; D], x: [usize; D]) -> usize {
        (0..D).rev().fold(0, |s, mu| s * sides[mu] + x[mu])
    }
    fn coordinates(&self, s: usize) -> [usize; D] {
        Self::coordinates_of(&self.sides, s)
    }
}

/// The factor W with plaquette half-trace a0(U(s,mu) W), for the plaquette on the forward or backward side in direction nu.
/// Returns also the three other links of that plaquette.
fn plaquette_partner(g: &Grid, u: &[Quaternion], s: usize, mu: usize, nu: usize, up: bool) -> Option<(Quaternion, [usize; 3])> {
    let xm = g.fwd[s][mu];
    if xm == usize::MAX {
        return None;
    }
    if up {
        let xn = g.fwd[s][nu];
        if xn == usize::MAX {
            return None;
        }
        let l = [xm * D + nu, xn * D + mu, s * D + nu];
        Some((u[l[0]].mul(u[l[1]].conj()).mul(u[l[2]].conj()), l))
    } else {
        let y = g.bwd[s][nu];
        if y == usize::MAX {
            return None;
        }
        let l = [g.fwd[y][mu] * D + nu, y * D + mu, y * D + nu];
        Some((u[l[0]].conj().mul(u[l[1]].conj()).mul(u[l[2]]), l))
    }
}

fn staple(g: &Grid, u: &[Quaternion], s: usize, mu: usize) -> Quaternion {
    let mut w = Quaternion::ZERO;
    for nu in (0..D).filter(|&nu| nu != mu) {
        for up in [true, false] {
            if let Some((p, _)) = plaquette_partner(g, u, s, mu, nu, up) {
                w = w.add(p);
            }
        }
    }
    w
}

fn update(g: &Grid, u: &mut [Quaternion], free: &[usize], beta: f64, seed: u64, sweep: u32) {
    for &l in free {
        let w = staple(g, u, l / D, l % D);
        u[l] = heat_bath(w, beta, &mut Stream::new(seed, sweep, l as u32, 0));
    }
    for _ in 0..2 {
        for &l in free {
            let w = staple(g, u, l / D, l % D);
            u[l] = overrelax(u[l], w).normalized();
        }
    }
}

/// Jackknife over 20 contiguous blocks of a function of column means.
fn jackknife(rows: &[Vec<f64>], f: &dyn Fn(&[f64]) -> f64) -> (f64, f64) {
    let (blocks, k) = (20, rows[0].len());
    let size = rows.len() / blocks;
    let used = size * blocks;
    let mut total = vec![0.0; k];
    let mut part = vec![vec![0.0; k]; blocks];
    for (i, r) in rows[..used].iter().enumerate() {
        for j in 0..k {
            total[j] += r[j];
            part[i / size][j] += r[j];
        }
    }
    let mean: Vec<f64> = total.iter().map(|t| t / used as f64).collect();
    let del: Vec<f64> = (0..blocks)
        .map(|b| f(&(0..k).map(|j| (total[j] - part[b][j]) / (used - size) as f64).collect::<Vec<_>>()))
        .collect();
    let avg = del.iter().sum::<f64>() / blocks as f64;
    let var = del.iter().map(|x| (x - avg).powi(2)).sum::<f64>() * (blocks - 1) as f64 / blocks as f64;
    (f(&mean), var.sqrt())
}

fn slab(p: usize, l: usize, beta: f64, therm: usize, meas: usize, every: usize, seed: u64) {
    let g = Grid::new([p, l, l, l], true);
    let sites: usize = p * l * l * l;
    let free: Vec<usize> = (0..sites * D).collect();
    let mut u = vec![Quaternion::IDENTITY; sites * D];
    if seed % 2 == 1 {
        for (i, q) in u.iter_mut().enumerate() {
            *q = haar(&mut Stream::new(seed, u32::MAX, i as u32, 1));
        }
    }
    let mut sweep = 0u32;
    for _ in 0..therm {
        update(&g, &mut u, &free, beta, seed, sweep);
        sweep += 1;
    }
    let vol = l * l * l;
    let mut rows = Vec::with_capacity(meas);
    for _ in 0..meas {
        for _ in 0..every {
            update(&g, &mut u, &free, beta, seed, sweep);
            sweep += 1;
        }
        let mut phi = vec![0.0; vol];
        for (k, f) in phi.iter_mut().enumerate() {
            let mut s = k * p; // coordinate 0 runs fastest
            let mut w = Quaternion::IDENTITY;
            for _ in 0..p {
                w = w.mul(u[s * D]);
                s = g.fwd[s][0];
            }
            *f = w.half_trace();
        }
        let mut plaq = 0.0;
        for s in 0..sites {
            for nu in 1..D {
                plaq += u[s * D].mul(plaquette_partner(&g, &u, s, 0, nu, true).unwrap().0).half_trace();
            }
        }
        let m = phi.iter().sum::<f64>() / vol as f64;
        let sq = phi.iter().map(|x| x * x).sum::<f64>() / vol as f64;
        let mut row = vec![m * m, m.powi(4), sq, plaq / (3 * sites) as f64, 0.0];
        let mut corr = vec![0.0; l / 2 + 1];
        let strides = [1, l, l * l];
        for st in strides {
            let mut plane = vec![0.0; l];
            for (k, f) in phi.iter().enumerate() {
                plane[(k / st) % l] += f / (l * l) as f64;
            }
            let (mut re, mut im) = (0.0, 0.0);
            for (x, v) in plane.iter().enumerate() {
                let a = 2.0 * std::f64::consts::PI * x as f64 / l as f64;
                re += v * a.cos();
                im += v * a.sin();
            }
            // |phi^(p)|^2 = |sum_x e^{ipx} phi|^2 / L^3 = L^4 |plane sum|^2 / L^3
            let e = 2.0 * (1.0 - (2.0 * std::f64::consts::PI / l as f64).cos());
            row[4] += e * (re * re + im * im) * l as f64 / 3.0;
            for (r, c) in corr.iter_mut().enumerate() {
                *c += (0..l).map(|x| plane[x] * plane[(x + r) % l]).sum::<f64>() / (3 * l) as f64;
            }
        }
        row.extend(corr);
        rows.push(row);
    }
    let c_p = ((1.0 + 4.0 / beta).powi(p as i32) - 1.0) / 4.0;
    let show = |name: &str, f: &dyn Fn(&[f64]) -> f64| {
        let (v, e) = jackknife(&rows, f);
        println!("  {name:<14} {v:.6} +- {e:.6}");
        v
    };
    println!("slab P={p} L={l} beta={beta} therm={therm} meas={meas} every={every} seed={seed} c_P={c_p:.6}");
    show("m2", &|c| c[0]);
    show("Q", &|c| c[1] / (c[0] * c[0]));
    show("phi2", &|c| c[2]);
    let uu = show("u", &|c| c[3]);
    show("E|phi(p)|^2", &|c| c[4]);
    if p == 2 {
        println!("  sharper bound 4/b^2 + 2u/b = {:.6}", 4.0 / (beta * beta) + 2.0 * uu / beta);
    }
    for r in 0..=l / 2 {
        show(&format!("C({r})"), &|c| c[5 + r]);
    }
}

fn pinned_box(n: usize, pins: &str, beta: f64, therm: usize, meas: usize, seed: u64) {
    let g = Grid::new([n + 2; D], false);
    let sites = (n + 2).pow(4);
    let inside = |x: [usize; D]| x.iter().all(|&c| (1..=n).contains(&c));
    let in_v: Vec<bool> = (0..sites * D)
        .map(|l| {
            let (s, mu) = (l / D, l % D);
            g.fwd[s][mu] != usize::MAX && inside(g.coordinates(s)) && inside(g.coordinates(g.fwd[s][mu]))
        })
        .collect();
    let free: Vec<usize> = (0..sites * D).filter(|&l| in_v[l]).collect();
    let mut u: Vec<Quaternion> = (0..sites * D)
        .map(|i| if pins == "haar" { haar(&mut Stream::new(seed, u32::MAX, i as u32, 1)) } else { Quaternion::IDENTITY })
        .collect();
    // boundary links with the V-links that share a plaquette with them
    let mut boundary: Vec<(usize, Vec<(usize, usize, bool)>, Vec<usize>)> = Vec::new();
    for l in (0..sites * D).filter(|&l| !in_v[l] && g.fwd[l / D][l % D] != usize::MAX) {
        let (mut plaqs, mut tests) = (Vec::new(), Vec::new());
        for nu in (0..D).filter(|&nu| nu != l % D) {
            for up in [true, false] {
                if let Some((_, o)) = plaquette_partner(&g, &u, l / D, l % D, nu, up) {
                    let hit: Vec<usize> = o.iter().copied().filter(|&e| in_v[e]).collect();
                    if !hit.is_empty() {
                        plaqs.push((l, nu, up));
                        tests.extend(hit);
                    }
                }
            }
        }
        if !plaqs.is_empty() {
            boundary.push((l, plaqs, tests));
        }
    }
    let mut ef: Vec<Vec<[[f64; 4]; 4]>> = boundary.iter().map(|b| vec![[[0.0; 4]; 4]; b.2.len()]).collect();
    let mut fm = vec![[0.0; 4]; boundary.len()];
    let mut em = vec![[0.0; 4]; sites * D];
    for sweep in 0..(therm + meas) as u32 {
        update(&g, &mut u, &free, beta, seed, sweep);
        if (sweep as usize) < therm {
            continue;
        }
        for &e in &free {
            let c = comps(u[e]);
            (0..4).for_each(|a| em[e][a] += c[a]);
        }
        for (i, (l, plaqs, tests)) in boundary.iter().enumerate() {
            let w = plaqs.iter().fold(Quaternion::ZERO, |w, &(_, nu, up)| w.add(plaquette_partner(&g, &u, l / D, l % D, nu, up).unwrap().0));
            let f = comps(w.conj()); // a0(U W) = U . conj(W)
            (0..4).for_each(|a| fm[i][a] += f[a]);
            for (j, &e) in tests.iter().enumerate() {
                let c = comps(u[e]);
                for a in 0..4 {
                    for b in 0..4 {
                        ef[i][j][a][b] += c[a] * f[b];
                    }
                }
            }
        }
    }
    let nm = meas as f64;
    let (mut total, mut tangential, mut crossing) = (0.0, (0.0, 0usize), (0.0, 0usize));
    for (i, (l, _, tests)) in boundary.iter().enumerate() {
        let units = [Quaternion::new(0.0, 1.0, 0.0, 0.0), Quaternion::new(0.0, 0.0, 1.0, 0.0), Quaternion::new(0.0, 0.0, 0.0, 1.0)];
        let best = units
            .iter()
            .map(|&q| {
                let d = comps(u[*l].mul(q));
                (0..tests.len())
                    .map(|j| {
                        let e = tests[j];
                        (0..4)
                            .map(|a| (0..4).map(|b| (ef[i][j][a][b] / nm - em[e][a] / nm * fm[i][b] / nm) * d[b]).sum::<f64>().powi(2))
                            .sum::<f64>()
                            .sqrt()
                    })
                    .sum::<f64>()
                    * beta
            })
            .fold(0.0, f64::max);
        total += best;
        let side = if tests.len() == 1 { &mut tangential } else { &mut crossing };
        side.0 += best;
        side.1 += 1;
    }
    let r = total / free.len() as f64;
    println!(
        "box n={n} pins={pins} beta={beta} therm={therm} meas={meas} seed={seed} |V|={} |dV|={} R_low={r:.5} n*R_low/(18 beta)={:.5} one-partner mean={:.5} ({}) several-partner mean={:.5} ({})",
        free.len(), boundary.len(), r * n as f64 / (18.0 * beta), tangential.0 / tangential.1.max(1) as f64, tangential.1, crossing.0 / crossing.1.max(1) as f64, crossing.1
    );
}

fn cholesky(a: &mut [Vec<f64>]) {
    let n = a.len();
    for j in 0..n {
        let (done, rest) = a.split_at_mut(j);
        let row = &mut rest[0];
        for (k, r) in done.iter().enumerate() {
            let s: f64 = (0..k).map(|i| row[i] * r[i]).sum();
            row[k] = (row[k] - s) / r[k];
        }
        let s: f64 = (0..j).map(|i| row[i] * row[i]).sum();
        assert!(row[j] - s > 0.0, "not positive definite");
        row[j] = (row[j] - s).sqrt();
    }
}

fn solve(c: &[Vec<f64>], b: &mut [f64]) {
    let n = b.len();
    for i in 0..n {
        let s: f64 = (0..i).map(|k| c[i][k] * b[k]).sum();
        b[i] = (b[i] - s) / c[i][i];
    }
    for i in (0..n).rev() {
        let s: f64 = (i + 1..n).map(|k| c[k][i] * b[k]).sum();
        b[i] = (b[i] - s) / c[i][i];
    }
}

/// R_V for the real field with energy |dA|^2/2 + mu2 |A|^2/2 on the box [1,n]^4 (n >= 2). For mu2 = 0 the l1 norm is minimized over
/// interior gauge transformations by coordinate descent, which is exact for one interior site and an upper estimate otherwise.
fn gaussian_box(n: usize, mu2: f64) -> f64 {
    let g = Grid::new([n + 2; D], false);
    let sites = (n + 2).pow(4);
    let inside = |s: usize| g.coordinates(s).iter().all(|&c| (1..=n).contains(&c));
    let mut index = vec![usize::MAX; sites * D];
    let mut count = 0;
    for l in 0..sites * D {
        let y = g.fwd[l / D][l % D];
        if y != usize::MAX && inside(l / D) && inside(y) {
            index[l] = count;
            count += 1;
        }
    }
    let mut h = vec![vec![0.0; count]; count];
    let mut coupling = vec![Vec::<(usize, f64)>::new(); sites * D]; // boundary link -> (V link, matrix element)
    for s in 0..sites {
        for mu in 0..D {
            for nu in mu + 1..D {
                let (a, b) = (g.fwd[s][mu], g.fwd[s][nu]);
                if a == usize::MAX || b == usize::MAX {
                    continue;
                }
                let links = [(s * D + mu, 1.0), (a * D + nu, 1.0), (b * D + mu, -1.0), (s * D + nu, -1.0)];
                for &(l, x) in &links {
                    for &(k, y) in &links {
                        match (index[l], index[k]) {
                            (usize::MAX, _) => {}
                            (i, usize::MAX) => coupling[k].push((i, x * y)),
                            (i, j) => h[i][j] += x * y,
                        }
                    }
                }
            }
        }
    }
    (0..count).for_each(|i| h[i][i] += mu2);
    let interior: Vec<Vec<(usize, f64)>> = (0..sites)
        .filter(|&s| g.coordinates(s).iter().all(|&c| (2..n).contains(&c)))
        .map(|s| (0..D).flat_map(|mu| [(index[s * D + mu], -1.0), (index[g.bwd[s][mu] * D + mu], 1.0)]).collect())
        .collect();
    if mu2 == 0.0 {
        for star in &interior {
            for &(i, x) in star {
                for &(j, y) in star {
                    h[i][j] += x * y;
                }
            }
        }
    }
    cholesky(&mut h);
    let mut total = 0.0;
    for c in coupling.iter().filter(|c| !c.is_empty()) {
        let mut a = vec![0.0; count];
        c.iter().for_each(|&(i, x)| a[i] -= x);
        solve(&h, &mut a);
        if mu2 == 0.0 {
            for _ in 0..200 {
                for star in &interior {
                    let mut t: Vec<f64> = star.iter().map(|&(i, x)| a[i] * x).collect();
                    t.sort_by(f64::total_cmp);
                    let shift = 0.5 * (t[3] + t[4]);
                    star.iter().for_each(|&(i, x)| a[i] -= x * shift);
                }
            }
        }
        total += a.iter().map(|x| x.abs()).sum::<f64>();
    }
    total / count as f64
}

fn gauss() {
    println!("Gaussian test of the block criterion: rate = ln(1/R)/h, h = 1 for the single link and n for the box; gap: 2 cosh m - 2 = mu^2");
    for mu2 in [0.0, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0] {
        let gap = (1.0f64 + mu2 / 2.0).acosh();
        for n in 1..=4 {
            let r = if n == 1 { 18.0 / (6.0 + mu2) } else { gaussian_box(n, mu2) };
            let rate = if r < 1.0 { (1.0 / r).ln() / n as f64 } else { 0.0 };
            println!("mu2={mu2:<5} n={n} R={r:.6} rate={rate:.6} gap={gap:.6} {}", if rate <= gap && (mu2 > 0.0 || r >= 1.0) { "ok" } else { "VIOLATION" });
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let int = |i: usize| a[i].parse::<usize>().expect("integer argument");
    match a.first().map(String::as_str) {
        Some("slab") => slab(int(1), int(2), a[3].parse().unwrap(), int(4), int(5), int(6), int(7) as u64),
        Some("box") => pinned_box(int(1), &a[2], a[3].parse().unwrap(), int(4), int(5), int(6) as u64),
        Some("gauss") => gauss(),
        _ => eprintln!("usage: ym_glue1 slab P L beta therm meas every seed | box n flat|haar beta therm meas seed | gauss"),
    }
}
