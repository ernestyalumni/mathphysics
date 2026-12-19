//! YM-DS2r: independent checks of the hereditary SU(2) plaquette bounds of
//! YM-DS2 (reviewed commit e55f7c0c). Registration:
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-DS2r/registration.md.
//! A: source vMF constants by Bessel series. B: universal point.
//! C: period-two rows by a linear solve on a side-eight lattice.
//! D: the closed form of K_{i,j}. Floating point; standard library only.

const L: usize = 8;

struct Tally {
    checks: u64,
    fails: u64,
}
impl Tally {
    fn check(&mut self, ok: bool, what: &str) {
        self.checks += 1;
        if !ok {
            self.fails += 1;
            println!("  FAIL {}", what);
        }
    }
}

// ------------------------------------------------------------ Bessel

fn bessel_i(nu: u32, x: f64) -> f64 {
    // sum_k (x/2)^(2k+nu) / (k! (k+nu)!)
    let h = x / 2.0;
    let mut term = h.powi(nu as i32);
    for j in 1..=nu {
        term /= j as f64;
    }
    let mut sum = term;
    for k in 1..200 {
        term *= h * h / ((k as f64) * ((k + nu) as f64));
        sum += term;
        if term < 1e-30 * sum {
            break;
        }
    }
    sum
}

fn a_of(x: f64) -> f64 {
    bessel_i(2, x) / bessel_i(1, x)
}
fn a1_riccati(x: f64) -> f64 {
    let a = a_of(x);
    1.0 - a * a - 3.0 * a / x
}
fn a2_riccati(x: f64) -> f64 {
    let a = a_of(x);
    let a1 = a1_riccati(x);
    -2.0 * a * a1 - 3.0 * a1 / x + 3.0 * a / (x * x)
}

/// (min Hessian eigenvalue, max |grad|, max D3 norm) over 0 < r <= big_r
fn vmf_ball(big_r: f64) -> (f64, f64, f64) {
    let n = 2000;
    let mut lmin = 0.25f64;
    let mut d3 = 0.0f64;
    for k in 1..=n {
        let x = big_r * k as f64 / n as f64;
        let a = a_of(x);
        let a1 = a1_riccati(x);
        let a2 = a2_riccati(x);
        lmin = lmin.min(a / x).min(a1);
        let p = 3.0 * (x * a1 - a) / (x * x);
        d3 = d3.max(a2.abs()).max(2.0 / 3.0 * p.abs());
    }
    (lmin, a_of(big_r), d3)
}

fn part_a(t: &mut Tally) {
    println!("A. source vMF constants against Bessel series");
    // derivative identities by centered differences
    let mut worst1 = 0.0f64;
    let mut worst2 = 0.0f64;
    for k in 1..=40 {
        let x = 0.05 * k as f64;
        let h = 1e-4;
        let d1 = (a_of(x + h) - a_of(x - h)) / (2.0 * h);
        let d2 = (a1_riccati(x + h) - a1_riccati(x - h)) / (2.0 * h);
        worst1 = worst1.max((d1 - a1_riccati(x)).abs());
        worst2 = worst2.max((d2 - a2_riccati(x)).abs());
    }
    println!("  Riccati A' vs difference: max gap {:.2e}; A'' vs difference: max gap {:.2e}", worst1, worst2);
    t.check(worst1 < 1e-7 && worst2 < 1e-6, "Riccati identities");
    let (l144, _, d144) = vmf_ball(1.44);
    let a12 = a_of(1.2);
    println!("  ball 1.44: min Hess eigenvalue {:.6} (used >= 0.19), max D3 norm {:.6} (used <= 0.1); A(1.2) = {:.6} (used <= 0.285)", l144, d144, a12);
    t.check(l144 >= 0.19 && d144 <= 0.1 && a12 <= 0.285, "universal constants");
    for &beta in &[0.24f64, 0.25, 0.30, 0.31, 0.315] {
        let r6 = 6.0 * beta;
        let r5 = 5.0 * beta;
        let (lmin, _, d3) = vmf_ball(r6);
        let amax = a_of(r5);
        let u = 1.0 + (9.0 + r6 * r6).sqrt();
        let lam_bound = (8.0 - u) / (u * u);
        let a_bound = r5 / (1.0 + (9.0 + r5 * r5).sqrt());
        let v = 1.5 + (r6 * r6 + 6.25).sqrt();
        let m_bound = (r6 / 24.0).max(r6 * (5.0 * v + 8.0) / ((v + 1.0) * v * v * v));
        println!(
            "  beta {:.3}: series lambda_min {:.6} >= bound {:.6}; A(5b) {:.6} <= {:.6}; D3 {:.6} <= {:.6}",
            beta, lmin, lam_bound, amax, a_bound, d3, m_bound
        );
        t.check(lmin >= lam_bound - 1e-12 && amax <= a_bound + 1e-12 && d3 <= m_bound + 1e-12, "bound formulas on the safe side");
    }
}

// ------------------------------------------------------------ parameters

fn sq_lo(q: f64) -> f64 {
    (q.sqrt() * 1e6).floor() / 1e6
}
fn sq_hi(q: f64) -> f64 {
    sq_lo(q) + 1e-6
}

/// (s, C) as in bound.py, with its 1e-6 square-root rounding
fn params(beta: f64) -> (f64, f64) {
    let r = 6.0 * beta;
    let u = 1.0 + sq_hi(9.0 + r * r);
    let lam = (8.0 - u) / (u * u);
    let a = 5.0 * beta / (1.0 + sq_lo(9.0 + 25.0 * beta * beta));
    let vl = 1.5 + sq_lo(r * r + 6.25);
    let vu = 1.5 + sq_hi(r * r + 6.25);
    let m = (r / 24.0).max(r * (5.0 * vu + 8.0) / ((vl + 1.0) * vl * vl * vl));
    let osc = beta * beta * (0.25 - lam) / 2.0;
    let e = 1.0 + osc + osc * osc;
    let s = 0.25 + (e - 1.0) * e * 0.289;
    let c = beta * s * a + 5.0 / 3.0 * beta.powi(3) * m * e;
    (s, c)
}

fn part_b(t: &mut Tally) {
    println!("B. universal point beta = 6/25");
    let beta = 0.24f64;
    let tt = beta / 4.0;
    // rounded constants of the note
    let w = beta * beta * (0.25 - 0.19) / 2.0;
    let e = 1.0 + w + w * w;
    let s = 0.25 + (e - 1.0) * e * 0.289;
    let c = beta * s * 0.285 + 5.0 / 3.0 * beta.powi(3) * 0.1 * e;
    let alpha = 15.0 * beta * s * (1.0 + tt) / (1.0 - 2.0 * c);
    println!("  rounded constants: s = {:.10} C = {:.10} alpha = {:.12}", s, c, alpha);
    t.check(s < 0.25051 && c < 0.01945 && alpha < 0.995, "universal alpha (rounded)");
    // series constants, exact exponential and sqrt(1/12)
    let (lmin, _, d3) = vmf_ball(1.44);
    let a12 = a_of(1.2);
    let w2 = beta * beta * (0.25 - lmin) / 2.0;
    let s2 = 0.25 + (w2.exp() - 1.0) * w2.exp() * (1.0f64 / 12.0).sqrt();
    let c2 = beta * s2 * a12 + 5.0 / 3.0 * beta.powi(3) * d3 * w2.exp();
    let alpha2 = 15.0 * beta * s2 * (1.0 + tt) / (1.0 - 2.0 * c2);
    println!("  series constants: s = {:.10} C = {:.10} alpha = {:.12}", s2, c2, alpha2);
    t.check(alpha2 < alpha, "series alpha below rounded alpha");
}

// ------------------------------------------------------------ lattice

fn link_id(y: [usize; 4], mu: usize) -> usize {
    (((y[0] * L + y[1]) * L + y[2]) * L + y[3]) * 4 + mu
}
fn site_of(id: usize) -> ([usize; 4], usize) {
    let mu = id % 4;
    let mut r = id / 4;
    let mut y = [0usize; 4];
    for j in (0..4).rev() {
        y[j] = r % L;
        r /= L;
    }
    (y, mu)
}
fn class_text(id: usize) -> String {
    let (y, mu) = site_of(id);
    format!("{}{}{}{}:{}", y[0] % 2, y[1] % 2, y[2] % 2, y[3] % 2, mu)
}
fn shift(y: [usize; 4], mu: usize) -> [usize; 4] {
    let mut z = y;
    z[mu] = (z[mu] + 1) % L;
    z
}

/// classes "x0x1x2x3:mu" related by a permutation of the four axes
fn axis_related(a: &str, b: &str) -> bool {
    let pa: Vec<usize> = a[..4].chars().map(|c| if c == '1' { 1 } else { 0 }).collect();
    let pb: Vec<usize> = b[..4].chars().map(|c| if c == '1' { 1 } else { 0 }).collect();
    let ma: usize = a[5..].parse().unwrap();
    let mb: usize = b[5..].parse().unwrap();
    let mut perm = [0usize, 1, 2, 3];
    // all 24 permutations by Heap's algorithm on a small stack
    fn heap(k: usize, perm: &mut [usize; 4], out: &mut Vec<[usize; 4]>) {
        if k == 1 {
            out.push(*perm);
            return;
        }
        for i in 0..k {
            heap(k - 1, perm, out);
            if k % 2 == 0 {
                perm.swap(i, k - 1);
            } else {
                perm.swap(0, k - 1);
            }
        }
    }
    let mut all = Vec::new();
    heap(4, &mut perm, &mut all);
    all.iter().any(|s| {
        // new coordinate s[q] carries old coordinate q
        let mut nb = [0usize; 4];
        for q in 0..4 {
            nb[s[q]] = pa[q];
        }
        nb.iter().zip(pb.iter()).all(|(x, y)| x == y) && s[ma] == mb
    })
}

/// K_{i,j} by solving (I - C(J - I)) x = s e_i on the remaining sites
fn k_solve(s: f64, c: f64, tt: f64, w: &[f64], i: usize, j: usize) -> f64 {
    let rem: Vec<usize> = (0..w.len()).filter(|&h| h != j).collect();
    let n = rem.len();
    let mut a = vec![vec![0.0f64; n + 1]; n];
    for r in 0..n {
        for q in 0..n {
            a[r][q] = if r == q { 1.0 } else { -c };
        }
        a[r][n] = if rem[r] == i { s } else { 0.0 };
    }
    for col in 0..n {
        let piv = a[col][col];
        for q in col..=n {
            a[col][q] /= piv;
        }
        for r in 0..n {
            if r != col {
                let f = a[r][col];
                for q in col..=n {
                    a[r][q] -= f * a[col][q];
                }
            }
        }
    }
    let mut total = 0.0;
    for r in 0..n {
        let th = w[rem[r]] + tt * w[j];
        total += th * a[r][n];
    }
    total
}

fn part_c(t: &mut Tally) {
    println!("C. period-two rows, linear solve, side eight");
    let g116_w = "0001:0=7452,0001:1=7452,0001:2=7452,0001:3=6870,0010:0=7452,0010:1=7452,0010:2=6870,0010:3=7452,0011:0=9138,0011:1=9138,0011:2=8302,0011:3=8302,0100:0=7452,0100:1=6870,0100:2=7452,0100:3=7452,0101:0=9138,0101:1=8302,0101:2=9138,0101:3=8302,0110:0=9138,0110:1=8302,0110:2=8302,0110:3=9138,0111:0=9927,0111:1=9345,0111:2=9345,0111:3=9345,1000:0=6870,1000:1=7452,1000:2=7452,1000:3=7452,1001:0=8302,1001:1=9138,1001:2=9138,1001:3=8302,1010:0=8302,1010:1=9138,1010:2=8302,1010:3=9138,1011:0=9345,1011:1=9927,1011:2=9345,1011:3=9345,1100:0=8302,1100:1=8302,1100:2=9138,1100:3=9138,1101:0=9345,1101:1=9345,1101:2=9927,1101:3=9345,1110:0=9345,1110:1=9345,1110:2=9345,1110:3=9927,1111:0=10000,1111:1=10000,1111:2=10000,1111:3=10000";
    let w4f_w = "0001:0=7733,0001:1=8169,0001:2=8174,0001:3=7118,0010:0=6742,0010:1=7613,0010:2=6781,0010:3=6632,0011:0=7673,0011:2=8708,0011:3=9035,0100:0=8135,0100:1=5540,0100:2=6889,0100:3=8069,0101:0=8734,0101:2=9548,0101:3=9127,0110:0=8206,0110:2=8884,0110:3=8994,0111:1=8527,0111:2=8557,0111:3=9691,1000:0=5856,1000:1=6090,1000:2=6051,1000:3=6797,1001:0=8938,1001:1=8271,1001:2=9040,1010:0=7947,1010:1=7226,1011:0=9509,1011:2=6859,1011:3=8427,1100:1=7015,1100:3=8727,1101:0=9188,1101:1=8587,1101:2=9223,1101:3=8063,1110:0=8660,1110:1=7624,1110:2=7698,1110:3=7653,1111:0=10000,1111:1=9377,1111:3=8904";
    let w4f_fixed = ["0000:0", "0000:1", "0000:2", "0000:3", "1100:0", "1100:2", "1010:2", "1010:3", "0110:1", "1001:3", "0101:1", "0011:1", "1011:1", "0111:0", "1111:2"];
    let g116_fixed = ["0000:0", "0000:1", "0000:2", "0000:3"];
    // reviewed worst rows: (gauge, beta, weighted?, value, worst class)
    let reviewed: [(&str, f64, bool, f64, &str); 10] = [
        ("G116", 0.24, false, 0.993960649526, "0111:0"),
        ("G116", 0.24, true, 0.9432293248382253, "0001:3"),
        ("G116", 0.25, false, 1.041820013505, "0111:0"),
        ("G116", 0.25, true, 0.9884546278376068, "0001:3"),
        ("W4F", 0.30, false, 1.0540280222853333, "0111:3"),
        ("W4F", 0.30, true, 0.9517920394529484, "0100:1"),
        ("W4F", 0.31, false, 1.0954893802125, "0111:3"),
        ("W4F", 0.31, true, 0.9894006802468515, "0100:1"),
        ("W4F", 0.315, false, 1.1164493960491666, "0111:3"),
        ("W4F", 0.315, true, 1.008418974181584, "0100:1"),
    ];
    // plaquettes
    let nlinks = L * L * L * L * 4;
    let mut plaqs: Vec<[usize; 4]> = Vec::new();
    for a in 0..L {
        for b in 0..L {
            for c in 0..L {
                for d in 0..L {
                    let y = [a, b, c, d];
                    for mu in 0..4 {
                        for nu in mu + 1..4 {
                            plaqs.push([link_id(y, mu), link_id(shift(y, mu), nu), link_id(shift(y, nu), mu), link_id(y, nu)]);
                        }
                    }
                }
            }
        }
    }
    let mut of_link: Vec<Vec<usize>> = vec![Vec::new(); nlinks];
    for (pi, p) in plaqs.iter().enumerate() {
        for &e in p {
            of_link[e].push(pi);
        }
    }
    // universal count: 18 distinct partners, each in five plaquettes without k
    {
        let k = link_id([4, 4, 4, 4], 0);
        let mut partners: Vec<usize> = Vec::new();
        for &pi in &of_link[k] {
            for &e in &plaqs[pi] {
                if e != k && !partners.contains(&e) {
                    partners.push(e);
                }
            }
        }
        let mut inc = 0;
        for &e in &partners {
            inc += of_link[e].iter().filter(|&&pi| !plaqs[pi].contains(&k)).count();
        }
        println!("  distinct partners {}, incidences (partner, plaquette without k) {}", partners.len(), inc);
        t.check(partners.len() == 18 && inc == 90, "universal count 18 x 5 = 90");
    }
    for (gname, fixed_list, wtext) in [("G116", &g116_fixed[..], g116_w), ("W4F", &w4f_fixed[..], w4f_w)] {
        let fixed_set: Vec<String> = fixed_list.iter().map(|s| s.to_string()).collect();
        let mut wmap: std::collections::HashMap<String, f64> = std::collections::HashMap::new();
        for item in wtext.split(',') {
            let mut it = item.split('=');
            let key = it.next().unwrap().to_string();
            let val: f64 = it.next().unwrap().parse().unwrap();
            wmap.insert(key, val);
        }
        let is_fixed = |e: usize| fixed_set.contains(&class_text(e));
        // free classes, in the order of the reviewed listing
        let mut free_cls: Vec<String> = Vec::new();
        for x in 0..16usize {
            for mu in 0..4 {
                let s = format!("{}{}{}{}:{}", (x >> 3) & 1, (x >> 2) & 1, (x >> 1) & 1, x & 1, mu);
                if !fixed_set.contains(&s) {
                    free_cls.push(s);
                }
            }
        }
        t.check(free_cls.iter().all(|c| wmap.contains_key(c)) && wmap.len() == free_cls.len(), "weights cover the free classes");
        // geometry per class representative
        struct Row {
            cls: String,
            wk: f64,
            blocks: Vec<Vec<(f64, bool)>>,
        }
        let mut rows: Vec<Row> = Vec::new();
        let mut hist = std::collections::BTreeMap::new();
        let mut incid = 0usize;
        for cls in &free_cls {
            let b: Vec<usize> = cls[..4].chars().map(|c| if c == '1' { 1 } else { 0 }).collect();
            let mu: usize = cls[5..].parse().unwrap();
            let k = link_id([4 + b[0], 4 + b[1], 4 + b[2], 4 + b[3]], mu);
            assert!(class_text(k) == *cls);
            let mut partner = vec![false; nlinks];
            let mut fp = 0;
            for &pi in &of_link[k] {
                for &e in &plaqs[pi] {
                    if e != k && !partner[e] {
                        partner[e] = true;
                        if !is_fixed(e) {
                            fp += 1;
                        }
                    }
                }
            }
            *hist.entry(fp).or_insert(0usize) += 1;
            let mut blocks = Vec::new();
            for p in plaqs.iter() {
                if p.contains(&k) {
                    continue;
                }
                let bl: Vec<usize> = p.iter().cloned().filter(|&e| !is_fixed(e)).collect();
                if !bl.iter().any(|&e| partner[e]) {
                    continue;
                }
                blocks.push(bl.iter().map(|&e| (wmap[&class_text(e)], partner[e])).collect::<Vec<_>>());
            }
            incid += blocks.len();
            rows.push(Row { cls: cls.clone(), wk: wmap[cls], blocks });
        }
        println!("  {}: free classes {}, free-partner histogram {:?}, incidences {}", gname, free_cls.len(), hist, incid);
        if gname == "G116" {
            t.check(free_cls.len() == 60 && incid == 3792, "G116 geometry");
        } else {
            t.check(free_cls.len() == 49 && incid == 2604, "W4F geometry");
            let h: Vec<(usize, usize)> = hist.iter().map(|(a, b)| (*a, *b)).collect();
            t.check(h == vec![(10, 1), (11, 6), (12, 5), (13, 13), (14, 11), (15, 13)], "W4F histogram");
        }
        for rv in reviewed.iter().filter(|r| r.0 == gname) {
            let (_, beta, weighted, value, worst_cls) = *rv;
            let (s, c) = params(beta);
            let tt = beta / 4.0;
            let mut best = (0.0f64, String::new());
            let mut at_reviewed = f64::NAN;
            for row in &rows {
                let wk = if weighted { row.wk } else { 1.0 };
                let mut sum = 0.0;
                for bl in &row.blocks {
                    let mb = bl.len();
                    let mut top = 0.0f64;
                    for mask in 1usize..(1 << mb) {
                        let q: Vec<(f64, bool)> = (0..mb).filter(|&u| (mask >> u) & 1 == 1).map(|u| bl[u]).collect();
                        let w: Vec<f64> = q.iter().map(|x| if weighted { x.0 } else { 1.0 }).collect();
                        let m = q.len();
                        let mut val = 0.0;
                        for i in 0..m {
                            if !q[i].1 {
                                continue;
                            }
                            if m == 1 {
                                val += beta * w[i] / 4.0;
                            } else {
                                let mut kmin = f64::INFINITY;
                                for j in 0..m {
                                    if j != i {
                                        kmin = kmin.min(k_solve(s, c, tt, &w, i, j));
                                    }
                                }
                                val += beta * kmin;
                            }
                        }
                        top = top.max(val);
                    }
                    sum += top;
                }
                let ratio = sum / (6.0 * wk);
                if row.cls == worst_cls {
                    at_reviewed = ratio;
                }
                if ratio > best.0 {
                    best = (ratio, row.cls.clone());
                }
            }
            let rel = (best.0 - value).abs() / value;
            println!(
                "  {} beta {:.4} {}: worst row {:.12} at {} ; reviewed {:.12} at {} ; rel. gap {:.2e} ; pass {} / reviewed {}",
                gname,
                beta,
                if weighted { "weighted" } else { "unit" },
                best.0,
                best.1,
                value,
                worst_cls,
                rel,
                best.0 < 1.0,
                value < 1.0
            );
            t.check(rel < 1e-9 && best.1 == worst_cls && (best.0 < 1.0) == (value < 1.0), "row agreement");
            // addendum A: tie at the reviewed class, and an axis permutation between the classes
            let tie = ((at_reviewed - best.0) / best.0).abs();
            let perm_related = axis_related(&best.1, worst_cls);
            println!(
                "    addendum A: my ratio at the reviewed class {:.15} (gap to my maximum {:.2e}); classes related by an axis permutation: {}",
                at_reviewed, tie, perm_related
            );
            t.check(tie < 1e-12 && perm_related, "addendum A tie");
        }
    }
}

// ------------------------------------------------------------ part D

fn part_d(t: &mut Tally) {
    println!("D. closed form of K_(i,j) against the linear solve");
    let mut seed = 12345u64;
    let mut rnd = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((seed >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let mut worst = 0.0f64;
    for _ in 0..2000 {
        let beta = 0.2 + 0.15 * rnd();
        let (s, c) = params(beta);
        let tt = beta / 4.0;
        for m in 2..=4usize {
            let w: Vec<f64> = (0..m).map(|_| 0.5 + rnd()).collect();
            let wsum: f64 = w.iter().sum();
            let d = c / (1.0 - (m as f64 - 2.0) * c);
            for i in 0..m {
                for j in 0..m {
                    if i == j {
                        continue;
                    }
                    let solved = k_solve(s, c, tt, &w, i, j);
                    let th: Vec<f64> = (0..m).map(|h| w[h] + tt * w[j]).collect();
                    let sum_t: f64 = (0..m).filter(|&h| h != j).map(|h| th[h]).sum();
                    let form1 = s / (1.0 + c) * (th[i] + d * sum_t);
                    let form2 = s / (1.0 + c) * (w[i] + d * wsum + (tt + d * ((m as f64 - 1.0) * tt - 1.0)) * w[j]);
                    worst = worst.max(((solved - form1) / solved).abs()).max(((solved - form2) / solved).abs());
                }
            }
        }
    }
    println!("  max relative gap {:.2e}", worst);
    t.check(worst < 1e-12, "closed form");
}

fn main() {
    let mut t = Tally { checks: 0, fails: 0 };
    part_a(&mut t);
    part_b(&mut t);
    part_d(&mut t);
    part_c(&mut t);
    println!("checks {} failures {}", t.checks, t.fails);
}
