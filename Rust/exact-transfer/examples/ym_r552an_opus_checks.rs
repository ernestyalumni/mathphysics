//! YM-R552an-opus: validation checks T1-T5 registered in
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R552an-opus/registration.md.
//! Standard library only; double precision; validations, not certificates.
//! Build: rustc -O ym_r552an_opus_checks.rs -o ym_r552an_opus_checks

use std::f64::consts::E;

const TOL: f64 = 1e-9;

fn viol(lhs: f64, rhs: f64) -> bool {
    lhs - rhs > TOL * rhs.abs().max(1.0)
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn unif(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn normal(&mut self) -> f64 {
        let u1 = self.unif().max(1e-300);
        let u2 = self.unif();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
}

fn spin(c: usize, i: usize) -> f64 {
    if (c >> i) & 1 == 1 {
        1.0
    } else {
        -1.0
    }
}

fn pdist(i: usize, j: usize, l: usize) -> usize {
    let d = if i > j { i - j } else { j - i };
    d.min(l - d)
}

/// Ring model: pair couplings J0 exp(-alpha d), field h, three-body K s_i s_{i+1} s_{i+3}.
#[derive(Clone, Copy)]
struct Params {
    j0: f64,
    alpha: f64,
    h: f64,
    k: f64,
}

fn log_weight(c: usize, l: usize, p: &Params, nn_only: bool) -> f64 {
    let mut e = 0.0;
    for i in 0..l {
        let si = spin(c, i);
        e += p.h * si;
        if nn_only {
            let j = (i + 1) % l;
            e += p.j0 * (-p.alpha).exp() * si * spin(c, j);
        } else {
            for j in (i + 1)..l {
                let d = pdist(i, j, l) as f64;
                e += p.j0 * (-p.alpha * d).exp() * si * spin(c, j);
            }
            e += p.k * si * spin(c, (i + 1) % l) * spin(c, (i + 3) % l);
        }
    }
    e
}

fn normalized_law(l: usize, p: &Params, nn_only: bool) -> Vec<f64> {
    let n = 1usize << l;
    let lw: Vec<f64> = (0..n).map(|c| log_weight(c, l, p, nn_only)).collect();
    let m = lw.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let w: Vec<f64> = lw.iter().map(|x| (x - m).exp()).collect();
    let z: f64 = w.iter().sum();
    w.iter().map(|x| x / z).collect()
}

// ---------------------------------------------------------------- T1
struct Ring {
    l: usize,
    n: usize,
    nu: Vec<f64>,
}

impl Ring {
    fn cube_mask(&self, x: usize) -> usize {
        let mut m = 0;
        for t in 0..self.n {
            m |= 1 << ((x + t) % self.l);
        }
        m
    }
    fn cube_cells(&self, x: usize) -> Vec<usize> {
        (0..self.n).map(|t| (x + t) % self.l).collect()
    }
    /// configurations obtained from c by setting the cube cells to all values
    fn cube_variants(&self, c: usize, x: usize) -> Vec<usize> {
        let cells = self.cube_cells(x);
        let mask = self.cube_mask(x);
        let base = c & !mask;
        (0..(1usize << self.n))
            .map(|z| {
                let mut cc = base;
                for (t, &cell) in cells.iter().enumerate() {
                    if (z >> t) & 1 == 1 {
                        cc |= 1 << cell;
                    }
                }
                cc
            })
            .collect()
    }
    fn proj(&self, f: &[f64], x: usize) -> Vec<f64> {
        let ncf = 1usize << self.l;
        let mut out = vec![0.0; ncf];
        for c in 0..ncf {
            let vs = self.cube_variants(c, x);
            let mut num = 0.0;
            let mut den = 0.0;
            for &v in &vs {
                num += self.nu[v] * f[v];
                den += self.nu[v];
            }
            out[c] = num / den;
        }
        out
    }
    fn osc_cube(&self, f: &[f64], x: usize) -> f64 {
        let ncf = 1usize << self.l;
        let mask = self.cube_mask(x);
        let mut best: f64 = 0.0;
        for c in 0..ncf {
            if c & mask != 0 {
                continue;
            }
            let vs = self.cube_variants(c, x);
            let mx = vs.iter().map(|&v| f[v]).fold(f64::NEG_INFINITY, f64::max);
            let mn = vs.iter().map(|&v| f[v]).fold(f64::INFINITY, f64::min);
            best = best.max(mx - mn);
        }
        best
    }
    fn mean(&self, f: &[f64]) -> f64 {
        self.nu.iter().zip(f).map(|(a, b)| a * b).sum()
    }
    fn inner(&self, f: &[f64], g: &[f64]) -> f64 {
        (0..f.len()).map(|c| self.nu[c] * f[c] * g[c]).sum()
    }
    fn var(&self, f: &[f64]) -> f64 {
        let m = self.mean(f);
        self.inner(f, f) - m * m
    }
    fn kavg(&self, f: &[f64]) -> Vec<f64> {
        let ncf = 1usize << self.l;
        let mut out = vec![0.0; ncf];
        for x in 0..self.l {
            let p = self.proj(f, x);
            for c in 0..ncf {
                out[c] += p[c] / self.l as f64;
            }
        }
        out
    }
    /// T_s f = exp(-s A) f, A = n^{-1} sum_x (I - P_x) = (M/n)(I - K)
    fn semigroup(&self, f: &[f64], s: f64) -> Vec<f64> {
        let lam = self.l as f64 / self.n as f64 * s;
        let ncf = f.len();
        let mut out = vec![0.0; ncf];
        let mut cur = f.to_vec();
        let mut wgt = (-lam).exp();
        let mut cum = 0.0;
        let mut m = 0usize;
        loop {
            for c in 0..ncf {
                out[c] += wgt * cur[c];
            }
            cum += wgt;
            if (1.0 - cum) < 1e-16 && (m as f64) > lam {
                break;
            }
            m += 1;
            if m > 400 {
                break;
            }
            cur = self.kavg(&cur);
            wgt *= lam / m as f64;
        }
        out
    }
    fn a_apply(&self, g: &[f64]) -> Vec<f64> {
        let ncf = g.len();
        let mut out = vec![0.0; ncf];
        for x in 0..self.l {
            let p = self.proj(g, x);
            for c in 0..ncf {
                out[c] += (g[c] - p[c]) / self.n as f64;
            }
        }
        out
    }
}

fn osc_total(f: &[f64]) -> f64 {
    let mx = f.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let mn = f.iter().cloned().fold(f64::INFINITY, f64::min);
    mx - mn
}

fn local_fn(l: usize, cells: &[usize], table: &[f64]) -> Vec<f64> {
    (0..(1usize << l))
        .map(|c| {
            let mut idx = 0;
            for (t, &cell) in cells.iter().enumerate() {
                if (c >> cell) & 1 == 1 {
                    idx |= 1 << t;
                }
            }
            table[idx]
        })
        .collect()
}

fn t1(rng: &mut Rng) -> bool {
    println!("== T1: R552an Section 3 on an explicit nonlocal ring (L=10, n=2)");
    let l = 10;
    let n = 2;
    let sets = [
        ("P1", Params { j0: 0.3, alpha: 0.7, h: 0.1, k: 0.0 }),
        ("P2", Params { j0: 1.2, alpha: 0.4, h: 0.2, k: 0.3 }),
    ];
    let mut all_ok = true;
    for (name, p) in sets.iter() {
        let ring = Ring { l, n, nu: normalized_law(l, p, false) };
        // c_(y,x)
        let mut c = vec![vec![0.0f64; l]; l]; // c[y][x]
        let mut c13_viol = 0;
        let mut c13_min_slack = f64::INFINITY;
        for y in 0..l {
            let my = ring.cube_mask(y);
            for x in 0..l {
                if x == y {
                    continue;
                }
                let s_mask = ring.cube_mask(x) & !my;
                let s_cells: Vec<usize> = (0..l).filter(|i| (s_mask >> i) & 1 == 1).collect();
                let mut best: f64 = 0.0;
                if !s_cells.is_empty() {
                    for ext in 0..(1usize << l) {
                        if ext & my != 0 {
                            continue;
                        }
                        // conditional V_y law given exterior ext
                        let vs = ring.cube_variants(ext, y);
                        let z: f64 = vs.iter().map(|&v| ring.nu[v]).sum();
                        let pa: Vec<f64> = vs.iter().map(|&v| ring.nu[v] / z).collect();
                        for alt in 0..(1usize << s_cells.len()) {
                            let mut ext2 = ext & !s_mask;
                            for (t, &cell) in s_cells.iter().enumerate() {
                                if (alt >> t) & 1 == 1 {
                                    ext2 |= 1 << cell;
                                }
                            }
                            if ext2 == ext {
                                continue;
                            }
                            let vs2 = ring.cube_variants(ext2, y);
                            let z2: f64 = vs2.iter().map(|&v| ring.nu[v]).sum();
                            let tv: f64 = vs2
                                .iter()
                                .zip(pa.iter())
                                .map(|(&v, &q)| (ring.nu[v] / z2 - q).abs())
                                .sum::<f64>()
                                / 2.0;
                            best = best.max(tv);
                        }
                    }
                }
                c[y][x] = best;
                // interaction sum over terms meeting V_y and V_x \ V_y
                let mut isum = 0.0;
                for i in 0..l {
                    for j in (i + 1)..l {
                        let t = (1usize << i) | (1usize << j);
                        if t & my != 0 && t & s_mask != 0 {
                            isum += p.j0 * (-p.alpha * pdist(i, j, l) as f64).exp();
                        }
                    }
                    let t3 = (1usize << i) | (1usize << ((i + 1) % l)) | (1usize << ((i + 3) % l));
                    if p.k != 0.0 && t3 & my != 0 && t3 & s_mask != 0 {
                        isum += p.k.abs();
                    }
                }
                let bound = isum.min(1.0);
                c13_min_slack = c13_min_slack.min(bound - best);
                if viol(best, bound) {
                    c13_viol += 1;
                }
            }
        }
        println!("  [{}] C13 violations {} min slack {:.3e}; max c = {:.4}", name, c13_viol, c13_min_slack,
            c.iter().flatten().cloned().fold(0.0, f64::max));
        all_ok &= c13_viol == 0;

        // C6 on random full tables
        let mut c6_viol = 0;
        let mut c6_min_slack = f64::INFINITY;
        for _ in 0..6 {
            let f: Vec<f64> = (0..(1usize << l)).map(|_| rng.normal()).collect();
            let oscs: Vec<f64> = (0..l).map(|x| ring.osc_cube(&f, x)).collect();
            for y in 0..l {
                let pf = ring.proj(&f, y);
                for x in 0..l {
                    let lhs = ring.osc_cube(&pf, x);
                    let rhs = oscs[x] + c[y][x] * oscs[y];
                    c6_min_slack = c6_min_slack.min(rhs - lhs);
                    if viol(lhs, rhs) {
                        c6_viol += 1;
                    }
                }
            }
        }
        println!("  [{}] C6 violations {} min slack {:.3e}", name, c6_viol, c6_min_slack);
        all_ok &= c6_viol == 0;

        let dist_base = |a: usize, b: usize| pdist(a, b, l) as f64 / n as f64;
        let zf: Vec<usize> = (0..l).filter(|&x| ring.cube_mask(x) & 0b11 != 0).collect();
        let gmask = (1usize << 5) | (1usize << 6);
        let zg: Vec<usize> = (0..l).filter(|&x| ring.cube_mask(x) & gmask != 0).collect();
        let sf = zf.len() as f64 / n as f64;
        let mut dstar = f64::INFINITY;
        for &a in &zf {
            for &b in &zg {
                dstar = dstar.min(dist_base(a, b));
            }
        }
        for &eta in [0.25f64, 0.5].iter() {
            let mut q: f64 = 0.0;
            for y in 0..l {
                let s: f64 = (0..l).map(|x| c[y][x] * (eta * dist_base(x, y)).exp()).sum();
                q = q.max(s / n as f64);
            }
            let mut v7 = 0;
            let mut v8 = 0;
            let mut v9 = 0;
            let mut v12 = 0;
            let mut n7_fail = 0;
            let mut s7 = f64::INFINITY;
            let mut s8 = f64::INFINITY;
            let mut s9 = f64::INFINITY;
            let mut s12 = f64::INFINITY;
            for _ in 0..4 {
                let ft: Vec<f64> = (0..4).map(|_| rng.normal()).collect();
                let gt: Vec<f64> = (0..4).map(|_| rng.normal()).collect();
                let f = local_fn(l, &[0, 1], &ft);
                let g = local_fn(l, &[5, 6], &gt);
                let of = osc_total(&f);
                let og = osc_total(&g);
                let ag = ring.a_apply(&g);
                let cov = ring.inner(&f, &g) - ring.mean(&f) * ring.mean(&g);
                let varg = ring.var(&g);
                for &s in [0.25f64, 0.5, 1.0, 2.0, 4.0].iter() {
                    let tf = ring.semigroup(&f, s);
                    let oscs: Vec<f64> = (0..l).map(|x| ring.osc_cube(&tf, x)).collect();
                    let wsum: f64 = (0..l)
                        .map(|x| {
                            let dz = zf.iter().map(|&z| dist_base(x, z)).fold(f64::INFINITY, f64::min);
                            (eta * dz).exp() * oscs[x]
                        })
                        .sum::<f64>()
                        / n as f64;
                    let r7 = sf * of * (q * s).exp();
                    s7 = s7.min(r7 - wsum);
                    if viol(wsum, r7) {
                        v7 += 1;
                    }
                    if viol(wsum, sf * of) {
                        n7_fail += 1;
                    }
                    let jn: f64 = oscs.iter().map(|o| o * o).sum::<f64>() / n as f64;
                    let r8 = sf * of * of * (q * s).exp();
                    s8 = s8.min(r8 - jn);
                    if viol(jn, r8) {
                        v8 += 1;
                    }
                    let lhs9 = ring.inner(&tf, &ag).abs();
                    let r9 = sf * of * og * (-eta * dstar).exp() * (q * s).exp();
                    s9 = s9.min(r9 - lhs9);
                    if viol(lhs9, r9) {
                        v9 += 1;
                    }
                    let r12 = (ring.var(&tf) * varg).sqrt() + s * sf * of * og * (-eta * dstar + q * s).exp();
                    s12 = s12.min(r12 - cov.abs());
                    if viol(cov.abs(), r12) {
                        v12 += 1;
                    }
                }
            }
            println!(
                "  [{}] eta={} Q={:.4} s_f={} d*={}: C7 viol {} (min slack {:.3e}), C8 viol {} ({:.3e}), C9 viol {} ({:.3e}), C12 viol {} ({:.3e}); N7 control failures {} of 20",
                name, eta, q, sf, dstar, v7, s7, v8, s8, v9, s9, v12, s12, n7_fail
            );
            all_ok &= v7 == 0 && v8 == 0 && v9 == 0 && v12 == 0 && n7_fail > 0;
        }
    }
    all_ok
}

// ---------------------------------------------------------------- T2
struct Seq {
    m: usize,
    p: Vec<Vec<f64>>, // p[i][prefix]: P(bit i = 1 | prefix)
    q: Vec<Vec<f64>>,
}

fn clampp(x: f64) -> f64 {
    x.max(1e-12).min(1.0 - 1e-12)
}

fn h2b(p: f64, q: f64) -> f64 {
    (1.0 - (p * q).sqrt() - ((1.0 - p) * (1.0 - q)).sqrt()).max(0.0)
}

fn seq_eval(s: &Seq) -> (f64, f64) {
    let m = s.m;
    // P(prefix) recursively
    let mut pp = vec![1.0f64];
    let mut qq = vec![1.0f64];
    let mut rhs = 0.0;
    for i in 0..m {
        let mut npp = vec![0.0; pp.len() * 2];
        let mut nqq = vec![0.0; qq.len() * 2];
        for pre in 0..pp.len() {
            let a = s.p[i][pre];
            let b = s.q[i][pre];
            rhs += pp[pre] * h2b(a, b);
            npp[2 * pre] = pp[pre] * (1.0 - a);
            npp[2 * pre + 1] = pp[pre] * a;
            nqq[2 * pre] = qq[pre] * (1.0 - b);
            nqq[2 * pre + 1] = qq[pre] * b;
        }
        pp = npp;
        qq = nqq;
    }
    let aff: f64 = pp.iter().zip(qq.iter()).map(|(a, b)| (a * b).sqrt()).sum();
    (1.0 - aff, rhs)
}

fn seq_random(m: usize, rng: &mut Rng) -> Seq {
    let p = (0..m).map(|i| (0..(1usize << i)).map(|_| clampp(rng.unif())).collect()).collect();
    let q = (0..m).map(|i| (0..(1usize << i)).map(|_| clampp(rng.unif())).collect()).collect();
    Seq { m, p, q }
}

fn seq_rare(m: usize, rng: &mut Rng) -> Seq {
    let mut s = seq_random(m, rng);
    let u = 1.0 + 5.0 * rng.unif();
    s.p[0][0] = clampp(10f64.powf(-u));
    s.q[0][0] = 0.5;
    // on the rare branch (first bit = 1) make later conditionals nearly disjoint;
    // prefixes are stored with the first bit as the most significant bit
    for i in 1..m {
        for pre in 0..(1usize << i) {
            let first = (pre >> (i - 1)) & 1;
            if first == 1 {
                if rng.unif() < 0.5 {
                    s.p[i][pre] = 0.999;
                    s.q[i][pre] = 0.001;
                } else {
                    s.p[i][pre] = 0.001;
                    s.q[i][pre] = 0.999;
                }
            } else {
                s.q[i][pre] = s.p[i][pre];
            }
        }
    }
    s
}

fn ratio(s: &Seq) -> (f64, f64, f64) {
    let (h2, rhs) = seq_eval(s);
    (h2, rhs, if rhs > 0.0 { h2 / rhs } else { 0.0 })
}

fn t2(rng: &mut Rng) -> bool {
    println!("== T2: R552aq (3) stopped Hellinger chain rule, constant 10");
    let mut viol_count = 0;
    let mut maxr: f64 = 0.0;
    let mut pool: Vec<(f64, Seq)> = Vec::new(); // the best 20 instances only
    for fam in 0..2 {
        let mut fam_max: f64 = 0.0;
        for t in 0..20000 {
            let m = 2 + (t % 7);
            let s = if fam == 0 { seq_random(m, rng) } else { seq_rare(m, rng) };
            let (h2, rhs, r) = ratio(&s);
            if viol(h2, 10.0 * rhs) {
                viol_count += 1;
            }
            maxr = maxr.max(r);
            fam_max = fam_max.max(r);
            if pool.len() < 20 || r > pool[pool.len() - 1].0 {
                pool.push((r, s));
                pool.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
                pool.truncate(20);
            }
        }
        println!("  family {} max ratio {:.4}", if fam == 0 { "(a) random" } else { "(b) rare jump" }, fam_max);
    }
    let seeds: Vec<Seq> = pool.into_iter().map(|x| x.1).collect();
    for mut s in seeds {
        let mut cur = ratio(&s).2;
        for _ in 0..2000 {
            let i = (rng.next() % s.m as u64) as usize;
            let pre = (rng.next() % (1u64 << i)) as usize;
            let which = rng.next() % 2;
            let old = if which == 0 { s.p[i][pre] } else { s.q[i][pre] };
            let lg = (old / (1.0 - old)).ln() + 0.7 * rng.normal();
            let new = clampp(1.0 / (1.0 + (-lg).exp()));
            if which == 0 { s.p[i][pre] = new } else { s.q[i][pre] = new }
            let (h2, rhs, r) = ratio(&s);
            if viol(h2, 10.0 * rhs) {
                viol_count += 1;
            }
            if r > cur {
                cur = r;
            } else if which == 0 {
                s.p[i][pre] = old
            } else {
                s.q[i][pre] = old
            }
        }
        maxr = maxr.max(cur);
    }
    println!("  C3 violations {}; maximal h^2 / sum E_P h^2 found {:.4}", viol_count, maxr);
    viol_count == 0
}

// ---------------------------------------------------------------- T3
fn obs_law_ising(k: usize, jh: f64, hh: f64, pf: f64, global: bool) -> Vec<f64> {
    // hidden Ising ring with field; observation o_i = s * sigma_i flipped w.p. pf
    let mut out = vec![0.0; 1usize << k];
    let em = |o: f64, a: f64| if o == a { 1.0 - pf } else { pf };
    for o in 0..(1usize << k) {
        let signs: Vec<f64> = if global { vec![1.0, -1.0] } else { vec![1.0] };
        let mut tot = 0.0;
        for &sg in &signs {
            // transfer matrix product, 2x2
            let mut m = [[1.0, 0.0], [0.0, 1.0]];
            for i in 0..k {
                let oi = spin(o, i);
                let mut t = [[0.0; 2]; 2];
                for a in 0..2 {
                    for b in 0..2 {
                        let sa = if a == 1 { 1.0 } else { -1.0 };
                        let sb = if b == 1 { 1.0 } else { -1.0 };
                        t[a][b] = em(oi, sg * sa) * (hh * sa).exp() * (jh * sa * sb).exp();
                    }
                }
                let mut nm = [[0.0; 2]; 2];
                for a in 0..2 {
                    for b in 0..2 {
                        nm[a][b] = m[a][0] * t[0][b] + m[a][1] * t[1][b];
                    }
                }
                m = nm;
            }
            tot += (m[0][0] + m[1][1]) / signs.len() as f64;
        }
        out[o] = tot;
    }
    let z: f64 = out.iter().sum();
    out.iter().map(|x| x / z).collect()
}

fn obs_law_global(k: usize, pf: f64) -> Vec<f64> {
    (0..(1usize << k))
        .map(|o| {
            let mut a = 0.5;
            let mut b = 0.5;
            for i in 0..k {
                let up = (o >> i) & 1 == 1;
                a *= if up { 1.0 - pf } else { pf };
                b *= if up { pf } else { 1.0 - pf };
            }
            a + b
        })
        .collect()
}

/// marginal of law over the listed coordinates (bit t of index = coordinate list[t])
fn marginal(law: &[f64], coords: &[usize]) -> Vec<f64> {
    let mut out = vec![0.0; 1usize << coords.len()];
    for (o, &pr) in law.iter().enumerate() {
        let mut idx = 0;
        for (t, &cc) in coords.iter().enumerate() {
            if (o >> cc) & 1 == 1 {
                idx |= 1 << t;
            }
        }
        out[idx] += pr;
    }
    out
}

fn t3() -> bool {
    println!("== T3: R552aq (5) delta^2 <= 200 J on hidden-variable models (12 observed sites)");
    let k = 12;
    let mut ok = true;
    let mut maxratio: f64 = 0.0;
    let mut models: Vec<(String, Vec<f64>)> = Vec::new();
    for &jh in [0.4f64, 1.0].iter() {
        for &pf in [0.1f64, 0.3].iter() {
            models.push((format!("H1 J={} p={}", jh, pf), obs_law_ising(k, jh, 0.5, pf, false)));
            models.push((format!("H3 J={} p={}", jh, pf), obs_law_ising(k, jh, 0.5, pf, true)));
        }
    }
    for &pf in [0.1f64, 0.3].iter() {
        models.push((format!("H2 p={}", pf), obs_law_global(k, pf)));
    }
    for (name, law) in models.iter() {
        for &hc in [0usize, 1, 2].iter() {
            let v = vec![0usize, 1];
            let mut cset: Vec<usize> = Vec::new();
            for t in 1..=hc {
                cset.push((k - t) % k);
                cset.push(1 + t);
            }
            cset.sort();
            let dset: Vec<usize> = (0..k).filter(|i| !v.contains(i) && !cset.contains(i)).collect();
            // delta
            let mut coords = cset.clone();
            coords.extend(v.iter());
            coords.extend(dset.iter());
            let nc = cset.len();
            let nv = v.len();
            let nd = dset.len();
            let mar = marginal(law, &coords);
            let mut delta = 0.0;
            for c in 0..(1usize << nc) {
                let mut pc = 0.0;
                let mut pvc = vec![0.0; 1 << nv];
                let mut pdc = vec![0.0; 1 << nd];
                for vv in 0..(1usize << nv) {
                    for dd in 0..(1usize << nd) {
                        let pr = mar[c | (vv << nc) | (dd << (nc + nv))];
                        pc += pr;
                        pvc[vv] += pr;
                        pdc[dd] += pr;
                    }
                }
                let mut l1 = 0.0;
                for vv in 0..(1usize << nv) {
                    for dd in 0..(1usize << nd) {
                        let pr = mar[c | (vv << nc) | (dd << (nc + nv))];
                        l1 += (pr - pvc[vv] * pdc[dd] / pc).abs();
                    }
                }
                delta += l1 / 2.0; // = P(c) * TV(joint|c, product|c)
            }
            // J
            let mut jsum = 0.0;
            for (ie, &e) in v.iter().enumerate() {
                for (jf, &f) in dset.iter().enumerate() {
                    let mut z: Vec<usize> = cset.clone();
                    z.extend(v[..ie].iter());
                    z.extend(dset[..jf].iter());
                    let mut cc = z.clone();
                    cc.push(e);
                    cc.push(f);
                    let nz = z.len();
                    let mm = marginal(law, &cc);
                    for zz in 0..(1usize << nz) {
                        let mut pj = [[0.0; 2]; 2];
                        let mut pz = 0.0;
                        for a in 0..2 {
                            for b in 0..2 {
                                pj[a][b] = mm[zz | (a << nz) | (b << (nz + 1))];
                                pz += pj[a][b];
                            }
                        }
                        if pz <= 0.0 {
                            continue;
                        }
                        let pe = [(pj[0][0] + pj[0][1]) / pz, (pj[1][0] + pj[1][1]) / pz];
                        let pff = [(pj[0][0] + pj[1][0]) / pz, (pj[0][1] + pj[1][1]) / pz];
                        let mut aff = 0.0;
                        for a in 0..2 {
                            for b in 0..2 {
                                aff += (pj[a][b] / pz * pe[a] * pff[b]).sqrt();
                            }
                        }
                        jsum += pz * (1.0 - aff).max(0.0);
                    }
                }
            }
            let r = delta * delta / jsum;
            maxratio = maxratio.max(r);
            let bad = viol(delta * delta, 200.0 * jsum);
            ok &= !bad;
            println!("  {:<16} H={} delta={:.4e} J={:.4e} delta^2/J={:.3}{}", name, hc, delta, jsum, r, if bad { "  VIOLATION" } else { "" });
        }
    }
    println!("  C5 maximal delta^2/J = {:.3}", maxratio);
    ok
}

// ---------------------------------------------------------------- T4
fn t4(rng: &mut Rng) -> bool {
    println!("== T4: R552anrs exponent bookkeeping (10000 random parameter sets)");
    let mut ok = true;
    let mut max_rel: f64 = 0.0;
    let mut grid_far = 0;
    for _ in 0..10000 {
        let eta = 0.05 + 2.0 * rng.unif();
        let t = 0.1 + 3.0 * rng.unif();
        let ell = 0.2 + 5.0 * rng.unif();
        let om = 0.01 + 2.0 * rng.unif();
        let q = 20.0 * rng.unif();
        let d = 0.5 + 10.0 * rng.unif();
        let a = 0.5 + 200.0 * rng.unif();
        let mu_f = |s: f64| (om * s / 2.0).min(eta * t / ell - q * s / 2.0);
        let ss = 2.0 * eta * t / (ell * (om + q));
        let mus = eta * om * t / (ell * (om + q));
        let gas = eta * q * t / (2.0 * ell * (om + q));
        let smax = 2.0 * eta * t / (ell * q.max(1e-9)) * 1.0;
        let smax = smax.min(4.0 * ss);
        let mut best = f64::NEG_INFINITY;
        let mut barg = 0.0;
        for i in 0..=2000 {
            let s = smax * i as f64 / 2000.0;
            let m = mu_f(s);
            if m > best {
                best = m;
                barg = s;
            }
        }
        if (barg - ss).abs() > smax / 2000.0 * 1.0001 {
            grid_far += 1;
        }
        max_rel = max_rel.max(((mu_f(ss) - mus) / mus).abs());
        // balance of the two entries of mu at sigma_*
        max_rel = max_rel.max(((om * ss / 2.0 - (eta * t / ell - q * ss / 2.0)) / mus).abs());
        if q > 0.0 {
            max_rel = max_rel.max(((q * ss / 4.0 - gas) / gas).abs());
        }
        let lam = a / (4.0 * (mus + gas));
        let r1 = -mus + d / lam;
        let r2 = gas + (d - a / 4.0) / lam;
        max_rel = max_rel.max(((r1 - r2) / r1.abs().max(1e-12)).abs());
        let exp8 = -mus + 4.0 * d / a * (mus + gas);
        let rate9 = eta * om / (ell * (om + q)) * (1.0 - 4.0 * d / a * (1.0 + q / (2.0 * om)));
        max_rel = max_rel.max(((-exp8 / t - rate9) / rate9.abs().max(1e-12)).abs());
    }
    if max_rel > 1e-12 || grid_far > 0 {
        ok = false;
    }
    println!("  maximal relative identity error {:.3e}; grid maxima more than one step from sigma_*: {}", max_rel, grid_far);
    let _ = E;
    ok
}

/// Addendum 1 diagnostic: same parameter draws as t4, per-identity errors.
fn t4_diag(rng: &mut Rng) {
    println!("== T4 diagnostic (addendum 1)");
    let names = ["mu(sigma_*) = mu_*", "balance at sigma_*", "gamma_* = Q sigma_*/4", "two rates equal", "(8)/(-t) = (9)"];
    // (max rel err, err/scale at worst, ref/scale at worst)
    let mut worst = [(0.0f64, 0.0f64, 0.0f64); 5];
    let mut upd = |k: usize, diff: f64, reference: f64, scale: f64, w: &mut [(f64, f64, f64); 5]| {
        let rel = (diff / reference.abs().max(1e-12)).abs();
        if rel > w[k].0 {
            w[k] = (rel, (diff / scale).abs(), (reference / scale).abs());
        }
    };
    for _ in 0..10000 {
        let eta = 0.05 + 2.0 * rng.unif();
        let t = 0.1 + 3.0 * rng.unif();
        let ell = 0.2 + 5.0 * rng.unif();
        let om = 0.01 + 2.0 * rng.unif();
        let q = 20.0 * rng.unif();
        let d = 0.5 + 10.0 * rng.unif();
        let a = 0.5 + 200.0 * rng.unif();
        let ss = 2.0 * eta * t / (ell * (om + q));
        let mus = eta * om * t / (ell * (om + q));
        let gas = eta * q * t / (2.0 * ell * (om + q));
        let e1 = om * ss / 2.0;
        let e2 = eta * t / ell - q * ss / 2.0;
        upd(0, e1.min(e2) - mus, mus, mus.max(e1).max(eta * t / ell), &mut worst);
        upd(1, e1 - e2, mus, e1.max(eta * t / ell).max(q * ss / 2.0), &mut worst);
        if q > 0.0 {
            upd(2, q * ss / 4.0 - gas, gas, gas, &mut worst);
        }
        let lam = a / (4.0 * (mus + gas));
        let r1 = -mus + d / lam;
        let r2 = gas + (d - a / 4.0) / lam;
        upd(3, r1 - r2, r1.abs().max(1e-12), mus.max(d / lam).max(gas).max((a / 4.0) / lam), &mut worst);
        let exp8 = -mus + 4.0 * d / a * (mus + gas);
        let rate9 = eta * om / (ell * (om + q)) * (1.0 - 4.0 * d / a * (1.0 + q / (2.0 * om)));
        let scale9 = (eta * om / (ell * (om + q))) * (1.0f64).max(4.0 * d / a * (1.0 + q / (2.0 * om)));
        upd(4, -exp8 / t - rate9, rate9.abs().max(1e-12), scale9, &mut worst);
        // the draws of t4 are consumed identically: t4 draws 7 numbers per set
    }
    for k in 0..5 {
        let (rel, es, rs) = worst[k];
        let cancel = rs < 1e-3;
        let verdict = if rel <= 1e-12 { "within tolerance" } else if cancel && es < 1e-14 { "rounding (cancellation)" } else { "FINDING" };
        println!("  {:<24} max rel {:.3e}; at worst: err/scale {:.3e}, ref/scale {:.3e} -> {}", names[k], rel, es, rs, verdict);
    }
}

// ---------------------------------------------------------------- T5
fn kl_cond_stats(law: &[f64], vset: &[usize], cset: &[usize], dset: &[usize]) -> (f64, f64) {
    // returns (delta = E TV(nu(V|C,D), nu(V|C)), I(V;D|C))
    let mut coords = cset.to_vec();
    coords.extend(vset.iter());
    coords.extend(dset.iter());
    let nc = cset.len();
    let nv = vset.len();
    let nd = dset.len();
    let mar = marginal(law, &coords);
    let mut delta = 0.0;
    let mut info = 0.0;
    for c in 0..(1usize << nc) {
        let mut pc = 0.0;
        let mut pvc = vec![0.0; 1 << nv];
        let mut pdc = vec![0.0; 1 << nd];
        for vv in 0..(1usize << nv) {
            for dd in 0..(1usize << nd) {
                let pr = mar[c | (vv << nc) | (dd << (nc + nv))];
                pc += pr;
                pvc[vv] += pr;
                pdc[dd] += pr;
            }
        }
        for vv in 0..(1usize << nv) {
            for dd in 0..(1usize << nd) {
                let pr = mar[c | (vv << nc) | (dd << (nc + nv))];
                let prod = pvc[vv] * pdc[dd] / pc;
                delta += (pr - prod).abs() / 2.0;
                if pr > 0.0 {
                    info += pr * (pr / prod).ln();
                }
            }
        }
    }
    (delta, info)
}

fn t5() -> bool {
    println!("== T5: R552ar (5) on a translation-invariant ring (L=18, n=1, H=1, R=2, w=9)");
    let l = 18;
    let mut ok = true;
    for (name, p) in [
        ("P1", Params { j0: 0.3, alpha: 0.7, h: 0.1, k: 0.0 }),
        ("P2", Params { j0: 1.2, alpha: 0.4, h: 0.2, k: 0.3 }),
    ]
    .iter()
    {
        let nu = normalized_law(l, p, false);
        let ga = normalized_law(l, p, true);
        let kl: f64 = nu.iter().zip(ga.iter()).map(|(a, b)| if *a > 0.0 { a * (a / b).ln() } else { 0.0 }).sum();
        let dspec = kl / l as f64;
        let mut isum = 0.0;
        let mut first = (0.0, 0.0);
        for (wi, base) in [0usize, 9].iter().enumerate() {
            let v = vec![base + 4];
            let c = vec![base + 3, base + 5];
            let d: Vec<usize> = vec![*base, base + 1, base + 2, base + 6, base + 7, base + 8];
            let (delta, info) = kl_cond_stats(&nu, &v, &c, &d);
            isum += info;
            if wi == 0 {
                first = (delta, info);
            }
        }
        let (delta, info) = first;
        let a_ok = !viol(2.0 * delta * delta, info);
        let b_ok = !viol(info, 18.0 * dspec);
        let c_ok = !viol(isum, l as f64 * dspec);
        ok &= a_ok && b_ok && c_ok;
        println!(
            "  [{}] delta_W={:.4e} 2delta^2={:.4e} I={:.4e} (2w)d={:.4e} sum_i I_i={:.4e} L d={:.4e}  C5a {} C5b {} C5c {}",
            name, delta, 2.0 * delta * delta, info, 18.0 * dspec, isum, l as f64 * dspec,
            if a_ok { "ok" } else { "VIOLATION" }, if b_ok { "ok" } else { "VIOLATION" }, if c_ok { "ok" } else { "VIOLATION" }
        );
    }
    // parity control
    let lp = 12;
    for &b in [0.3f64, 0.9].iter() {
        let law: Vec<f64> = (0..(1usize << lp))
            .map(|c| {
                let mut par = 1.0;
                for i in 0..lp {
                    par *= spin(c, i);
                }
                (1.0 + b * par) / (1usize << lp) as f64
            })
            .collect();
        let unif = 1.0 / (1usize << lp) as f64;
        let kl: f64 = law.iter().map(|a| a * (a / unif).ln()).sum();
        let dspec = kl / lp as f64;
        let formula = ((1.0 + b) * (1.0 + b).ln() + (1.0 - b) * (1.0 - b).ln()) / (2.0 * lp as f64);
        let (delta_w, _) = kl_cond_stats(&law, &[4], &[3, 5], &[0, 1, 2, 6, 7, 8]);
        // full exterior TV of cell 4 vs collar law
        let ext: Vec<usize> = (0..lp).filter(|&i| i != 4).collect();
        let (delta_full, _) = kl_cond_stats(&law, &[4], &[3, 5], &ext.iter().cloned().filter(|&i| i != 3 && i != 5).collect::<Vec<_>>());
        let e1 = (dspec - formula).abs();
        let e2 = delta_w.abs();
        let e3 = (delta_full - b / 2.0).abs();
        let pok = e1 < 1e-12 && e2 < 1e-12 && e3 < 1e-12;
        ok &= pok;
        println!(
            "  parity b={}: d={:.6e} (formula err {:.1e}), window delta_W={:.1e}, full-exterior mean TV={:.6} (b/2 err {:.1e}) {}",
            b, dspec, e1, e2, delta_full, e3, if pok { "ok" } else { "MISMATCH" }
        );
    }
    ok
}

fn main() {
    let mut rng = Rng(0x5EED_5520_u64);
    if std::env::args().nth(1).as_deref() == Some("t4diag") {
        // replay T1-T3 so that the generator state equals that of run 1 at T4
        let _ = t1(&mut rng);
        let _ = t2(&mut rng);
        let _ = t3();
        t4_diag(&mut rng);
        return;
    }
    let r1 = t1(&mut rng);
    let r2 = t2(&mut rng);
    let r3 = t3();
    let r4 = t4(&mut rng);
    let r5 = t5();
    println!("SUMMARY T1 {} T2 {} T3 {} T4 {} T5 {}",
        if r1 { "PASS" } else { "FAIL" }, if r2 { "PASS" } else { "FAIL" },
        if r3 { "PASS" } else { "FAIL" }, if r4 { "PASS" } else { "FAIL" }, if r5 { "PASS" } else { "FAIL" });
}
