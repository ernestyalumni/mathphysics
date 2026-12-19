//! YM-DS2fr: checks of the equal-radius (YM-DS2e) and tangential (YM-DS2f)
//! Hessian-difference bounds with the exact vMF Hessian, and an independent
//! recomputation of the W4F worst rows with the tangential constant
//! (reviewed commit b69ec9b0). Registration:
//! docs/plans/yang-mills-mass-gap/ledger/evidence/YM-DS2fr/registration.md.
//! Floating point; standard library only.

const L: usize = 8;

// ------------------------------------------------------------ radial function

/// (Z, Z', Z'', Z''') at s
fn zser(s: f64) -> (f64, f64, f64, f64) {
    let (mut z0, mut z1, mut z2, mut z3) = (0.0, 0.0, 0.0, 0.0);
    let mut a = 1.0f64; // a_m = 1/(4^m m! (m+1)!)
    // powers s^(m-3), s^(m-2), s^(m-1), s^m kept incrementally
    let mut pw = [0.0f64; 4]; // pw[k] = s^(m-3+k) for m-3+k >= 0, else 0
    for m in 0..120usize {
        if m > 0 {
            a /= 4.0 * (m as f64) * ((m + 1) as f64);
        }
        // update powers for this m
        for k in 0..4 {
            let e = m as i64 - 3 + k as i64;
            pw[k] = if e < 0 { 0.0 } else if e == 0 { 1.0 } else { pw[k] * s };
        }
        let mf = m as f64;
        z0 += a * pw[3];
        z1 += a * mf * pw[2];
        z2 += a * mf * (mf - 1.0) * pw[1];
        z3 += a * mf * (mf - 1.0) * (mf - 2.0) * pw[0];
        if m > 8 && a * pw[3] < 1e-22 * z0 {
            break;
        }
    }
    (z0, z1, z2, z3)
}

/// (phi', phi'', phi''')
fn phis(s: f64) -> (f64, f64, f64) {
    let (z0, z1, z2, z3) = zser(s);
    let p1 = z1 / z0;
    let p2 = z2 / z0 - p1 * p1;
    let p3 = z3 / z0 - 3.0 * p1 * z2 / z0 + 2.0 * p1 * p1 * p1;
    (p1, p2, p3)
}

type V = [f64; 4];
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}
fn norm(a: V) -> f64 {
    dot(a, a).sqrt()
}
fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}
fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}
fn scale(k: f64, a: V) -> V {
    [k * a[0], k * a[1], k * a[2], k * a[3]]
}
fn grad_g(x: V) -> V {
    let (p1, _, _) = phis(dot(x, x));
    scale(2.0 * p1, x)
}
fn hess_g_apply(x: V, v: V) -> V {
    let (p1, p2, _) = phis(dot(x, x));
    add(scale(2.0 * p1, v), scale(4.0 * p2 * dot(x, v), x))
}
fn proj_tan(u: V, v: V) -> V {
    sub(v, scale(dot(u, v), u))
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        ((self.0.wrapping_mul(2685821657736338717) >> 11) as f64 + 0.5) / ((1u64 << 53) as f64)
    }
    fn normal(&mut self) -> f64 {
        let (a, b) = (self.next(), self.next());
        (-2.0 * a.ln()).sqrt() * (2.0 * std::f64::consts::PI * b).cos()
    }
    fn unit(&mut self) -> V {
        let v = [self.normal(), self.normal(), self.normal(), self.normal()];
        scale(1.0 / norm(v), v)
    }
}

#[derive(Clone, Copy)]
struct Sample {
    c: V,
    cp: V,
    u: V,
    t: f64,
}

/// (B1, B2, B3) ratios of left to right side
fn ratios(beta: f64, sm: &Sample) -> (f64, f64, f64) {
    let rho = norm(sm.c);
    let delta = sub(sm.cp, sm.c);
    let dn = norm(delta);
    if dn < 1e-9 {
        return (0.0, 0.0, 0.0);
    }
    let z = scale(sm.t * beta, sm.u);
    let x = add(sm.c, z);
    let xp = add(sm.cp, z);
    let d1 = proj_tan(sm.u, sub(hess_g_apply(xp, sm.u), hess_g_apply(x, sm.u)));
    let tb = sm.t * beta;
    let r1 = dn * ((rho + tb) / 48.0 + tb * (rho + tb).powi(2) / 384.0);
    let bu = scale(beta, sm.u);
    let full = scale(
        beta,
        sub(sub(grad_g(add(sm.cp, bu)), grad_g(add(sm.c, bu))), sub(grad_g(sm.cp), grad_g(sm.c))),
    );
    let tan = proj_tan(sm.u, full);
    let ltan = rho / 48.0 + beta / 96.0 + beta * rho * rho / 768.0 + rho * beta * beta / 576.0 + beta.powi(3) / 1536.0;
    let leq = rho / 48.0 + beta / 32.0 + beta * rho * rho / 384.0 + rho * beta * beta / 288.0 + beta.powi(3) / 768.0;
    (norm(d1) / r1, norm(tan) / (beta * beta * ltan * dn), norm(full) / (beta * beta * leq * dn))
}

fn random_sample(r: &mut Rng, beta: f64) -> Sample {
    let rho = 5.0 * beta * r.next().powf(0.25);
    let c = scale(rho, r.unit());
    let mode = r.next();
    let cp = if mode < 0.5 {
        scale(rho, r.unit())
    } else {
        // nearby point of the same norm
        let e = scale(1e-3 * (1.0 + 100.0 * r.next()), r.unit());
        let w = add(c, e);
        scale(rho / norm(w), w)
    };
    Sample { c, cp, u: r.unit(), t: r.next() }
}

fn perturb(r: &mut Rng, sm: &Sample, beta: f64, eps: f64) -> Sample {
    let mut s = *sm;
    let rho = norm(s.c);
    let which = (r.next() * 5.0) as usize;
    let jit = |r: &mut Rng, v: V| -> V { add(v, scale(eps, [r.normal(), r.normal(), r.normal(), r.normal()])) };
    match which {
        0 => {
            let w = jit(r, s.c);
            s.c = scale(rho / norm(w), w);
            s.cp = scale(rho / norm(s.cp), s.cp);
        }
        1 => {
            let w = jit(r, s.cp);
            s.cp = scale(rho / norm(w), w);
        }
        2 => {
            let w = jit(r, s.u);
            s.u = scale(1.0 / norm(w), w);
        }
        3 => s.t = (s.t + eps * r.normal()).clamp(0.0, 1.0),
        _ => {
            let nr = (rho * (1.0 + eps * r.normal())).clamp(1e-6, 5.0 * beta);
            s.c = scale(nr / rho, s.c);
            s.cp = scale(nr / rho, s.cp);
        }
    }
    s
}

// ------------------------------------------------------------ rows

fn sq_lo(q: f64) -> f64 {
    (q.sqrt() * 1e6).floor() / 1e6
}
fn sq_hi(q: f64) -> f64 {
    sq_lo(q) + 1e-6
}
/// (s, C_t) as in bound.py with tangential.py's substitution
fn params_t(beta: f64) -> (f64, f64) {
    let r = 6.0 * beta;
    let u = 1.0 + sq_hi(9.0 + r * r);
    let lam = (8.0 - u) / (u * u);
    let a = 5.0 * beta / (1.0 + sq_lo(9.0 + 25.0 * beta * beta));
    let osc = beta * beta * (0.25 - lam) / 2.0;
    let e = 1.0 + osc + osc * osc;
    let s = 0.25 + (e - 1.0) * e * 0.289;
    let lt = 11.0 / 96.0 * beta + (25.0 / 768.0 + 5.0 / 576.0 + 1.0 / 1536.0) * beta.powi(3);
    let ct = beta * s * a + 5.0 / 3.0 * beta.powi(3) * lt * e;
    (s, ct)
}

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
    (0..n).map(|r| (w[rem[r]] + tt * w[j]) * a[r][n]).sum()
}

fn link_id(y: [usize; 4], mu: usize) -> usize {
    (((y[0] * L + y[1]) * L + y[2]) * L + y[3]) * 4 + mu
}
fn class_text(id: usize) -> String {
    let mu = id % 4;
    let mut r = id / 4;
    let mut y = [0usize; 4];
    for j in (0..4).rev() {
        y[j] = r % L;
        r /= L;
    }
    format!("{}{}{}{}:{}", y[0] % 2, y[1] % 2, y[2] % 2, y[3] % 2, mu)
}
fn shift(y: [usize; 4], mu: usize) -> [usize; 4] {
    let mut z = y;
    z[mu] = (z[mu] + 1) % L;
    z
}

fn main() {
    let mut checks = 0u32;
    let mut fails = 0u32;
    let mut check = |ok: bool, what: &str| {
        checks += 1;
        if !ok {
            fails += 1;
            println!("  FAIL {}", what);
        }
    };

    println!("A. radial bounds of YM-DS2e (1)");
    let (p1, p2, p3) = phis(0.0);
    println!("  phi'(0) = {:.12} (1/8), phi''(0) = {:.12} (-1/192 = {:.12}), phi'''(0) = {:.12} (1/1536 = {:.12})", p1, p2, -1.0 / 192.0, p3, 1.0 / 1536.0);
    check((p1 - 0.125).abs() < 1e-14 && (p2 + 1.0 / 192.0).abs() < 1e-14 && (p3 - 1.0 / 1536.0).abs() < 1e-14, "series coefficients");
    let mut ok = true;
    let mut prev2 = f64::INFINITY;
    let mut prev3 = f64::INFINITY;
    for k in 0..=16000 {
        let s = k as f64 / 1000.0;
        let (_, q2, q3) = phis(s);
        if q2 > 1e-15 || q2.abs() > 1.0 / 192.0 + 1e-15 || q3 < -1e-15 || q3 > 1.0 / 1536.0 + 1e-15 || q2.abs() > prev2 + 1e-15 || q3 > prev3 + 1e-15 {
            ok = false;
        }
        prev2 = q2.abs();
        prev3 = q3;
    }
    let (_, q2e, q3e) = phis(16.0);
    println!("  s in [0,16]: phi'' <= 0, |phi''| <= 1/192 nonincreasing, 0 <= phi''' <= 1/1536 nonincreasing: {}; at s = 16: phi'' = {:.3e}, phi''' = {:.3e}", ok, q2e, q3e);
    check(ok, "radial bounds");

    println!("B. Hessian-difference inequalities with the exact vMF Hessian");
    let mut r = Rng(0xD1B54A32D192ED03);
    for &beta in &[0.25f64, 0.3163] {
        let mut worst = (0.0f64, 0.0f64, 0.0f64);
        for _ in 0..2_000_000 {
            let sm = random_sample(&mut r, beta);
            let (a, b, c) = ratios(beta, &sm);
            worst = (worst.0.max(a), worst.1.max(b), worst.2.max(c));
        }
        println!("  beta {}: random 2e6: max ratio B1 {:.6}, B2 (tangential) {:.6}, B3 (ambient) {:.6}", beta, worst.0, worst.1, worst.2);
        // local maximization of each ratio
        let mut climb = [0.0f64; 3];
        for target in 0..3 {
            for _ in 0..300 {
                let mut sm = random_sample(&mut r, beta);
                let val = |s: &Sample| -> f64 {
                    let (a, b, c) = ratios(beta, s);
                    [a, b, c][target]
                };
                let mut v = val(&sm);
                for step in 0..600 {
                    let eps = if step < 300 { 0.1 } else { 0.01 };
                    let cand = perturb(&mut r, &sm, beta, eps);
                    let vc = val(&cand);
                    if vc > v {
                        sm = cand;
                        v = vc;
                    }
                }
                climb[target] = climb[target].max(v);
            }
        }
        println!("  beta {}: hill climb (300 x 600): max ratio B1 {:.6}, B2 {:.6}, B3 {:.6}", beta, climb[0], climb[1], climb[2]);
        let m1 = worst.0.max(climb[0]);
        let m2 = worst.1.max(climb[1]);
        let m3 = worst.2.max(climb[2]);
        check(m1 < 1.0 && m2 < 1.0 && m3 < 1.0, "inequalities B1-B3");
    }

    println!("C. W4F worst rows with C_t (linear solve, side eight)");
    check(3163u64 * 155 > 49 * 10000, "0.3163 > 49/155");
    let w4f_fixed = ["0000:0", "0000:1", "0000:2", "0000:3", "1100:0", "1100:2", "1010:2", "1010:3", "0110:1", "1001:3", "0101:1", "0011:1", "1011:1", "0111:0", "1111:2"];
    let weights = [
        (0.3162f64, "0001:0=77770,0001:1=82160,0001:2=82071,0001:3=71871,0010:0=68089,0010:1=76816,0010:2=68651,0010:3=67036,0011:0=77190,0011:2=87659,0011:3=90648,0100:0=82056,0100:1=56404,0100:2=69433,0100:3=81180,0101:0=87762,0101:2=95809,0101:3=91772,0110:0=82765,0110:2=89394,0110:3=90545,0111:1=85578,0111:2=85887,0111:3=97093,1000:0=59611,1000:1=61887,1000:2=61489,1000:3=68812,1001:0=89853,1001:1=83360,1001:2=90729,1010:0=80170,1010:1=73144,1011:0=95199,1011:2=69032,1011:3=84645,1100:1=71226,1100:3=87997,1101:0=92178,1101:1=86409,1101:2=92495,1101:3=81288,1110:0=87019,1110:1=76992,1110:2=77786,1110:3=77122,1111:0=100000,1111:1=94036,1111:3=89424", 0.9994855821263193, "1000:1"),
        (0.3163f64, "0001:0=77770,0001:1=82160,0001:2=82071,0001:3=71872,0010:0=68090,0010:1=76816,0010:2=68651,0010:3=67036,0011:0=77190,0011:2=87660,0011:3=90648,0100:0=82056,0100:1=56404,0100:2=69433,0100:3=81180,0101:0=87762,0101:2=95809,0101:3=91772,0110:0=82765,0110:2=89394,0110:3=90545,0111:1=85578,0111:2=85888,0111:3=97093,1000:0=59611,1000:1=61888,1000:2=61490,1000:3=68812,1001:0=89854,1001:1=83360,1001:2=90729,1010:0=80170,1010:1=73144,1011:0=95199,1011:2=69032,1011:3=84645,1100:1=71226,1100:3=87997,1101:0=92179,1101:1=86409,1101:2=92496,1101:3=81288,1110:0=87019,1110:1=76992,1110:2=77786,1110:3=77122,1111:0=100000,1111:1=94036,1111:3=89424", 0.999855026453545, "1000:3"),
        (0.3164f64, "0001:0=77770,0001:1=82160,0001:2=82071,0001:3=71872,0010:0=68090,0010:1=76816,0010:2=68651,0010:3=67037,0011:0=77190,0011:2=87660,0011:3=90648,0100:0=82056,0100:1=56405,0100:2=69433,0100:3=81180,0101:0=87762,0101:2=95809,0101:3=91772,0110:0=82765,0110:2=89394,0110:3=90545,0111:1=85578,0111:2=85888,0111:3=97093,1000:0=59612,1000:1=61888,1000:2=61490,1000:3=68813,1001:0=89854,1001:1=83360,1001:2=90729,1010:0=80170,1010:1=73145,1011:0=95199,1011:2=69032,1011:3=84645,1100:1=71226,1100:3=87997,1101:0=92179,1101:1=86409,1101:2=92496,1101:3=81288,1110:0=87019,1110:1=76992,1110:2=77787,1110:3=77122,1111:0=100000,1111:1=94037,1111:3=89424", 1.0002256891744816, "0010:2"),
    ];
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
    let is_fixed = |e: usize| w4f_fixed.contains(&class_text(e).as_str());
    let mut free_cls: Vec<String> = Vec::new();
    for x in 0..16usize {
        for mu in 0..4 {
            let s = format!("{}{}{}{}:{}", (x >> 3) & 1, (x >> 2) & 1, (x >> 1) & 1, x & 1, mu);
            if !w4f_fixed.contains(&s.as_str()) {
                free_cls.push(s);
            }
        }
    }
    // geometry once: per class, blocks as lists of (class, is partner)
    let mut rows: Vec<(String, Vec<Vec<(String, bool)>>)> = Vec::new();
    for cls in &free_cls {
        let b: Vec<usize> = cls[..4].chars().map(|c| if c == '1' { 1 } else { 0 }).collect();
        let mu: usize = cls[5..].parse().unwrap();
        let k = link_id([4 + b[0], 4 + b[1], 4 + b[2], 4 + b[3]], mu);
        let mut partner = vec![false; nlinks];
        for &pi in &of_link[k] {
            for &e in &plaqs[pi] {
                if e != k {
                    partner[e] = true;
                }
            }
        }
        let mut blocks = Vec::new();
        for p in plaqs.iter() {
            if p.contains(&k) {
                continue;
            }
            let bl: Vec<usize> = p.iter().cloned().filter(|&e| !is_fixed(e)).collect();
            if !bl.iter().any(|&e| partner[e]) {
                continue;
            }
            blocks.push(bl.iter().map(|&e| (class_text(e), partner[e])).collect::<Vec<_>>());
        }
        rows.push((cls.clone(), blocks));
    }
    let incid: usize = rows.iter().map(|r| r.1.len()).sum();
    println!("  W4F free classes {}, incidences {}", free_cls.len(), incid);
    check(free_cls.len() == 49 && incid == 2604, "W4F geometry");
    for (beta, wtext, value, worst_cls) in weights.iter() {
        let mut wmap = std::collections::HashMap::new();
        for item in wtext.split(',') {
            let mut it = item.split('=');
            let key = it.next().unwrap().to_string();
            let val: f64 = it.next().unwrap().parse().unwrap();
            wmap.insert(key, val);
        }
        let (s, c) = params_t(*beta);
        let tt = beta / 4.0;
        let mut best = (0.0f64, String::new());
        for (cls, blocks) in &rows {
            let mut sum = 0.0;
            for bl in blocks {
                let mb = bl.len();
                let mut top = 0.0f64;
                for mask in 1usize..(1 << mb) {
                    let q: Vec<&(String, bool)> = (0..mb).filter(|&u| (mask >> u) & 1 == 1).map(|u| &bl[u]).collect();
                    let w: Vec<f64> = q.iter().map(|x| wmap[&x.0]).collect();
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
            let ratio = sum / (6.0 * wmap[cls]);
            if ratio > best.0 {
                best = (ratio, cls.clone());
            }
        }
        let rel = (best.0 - value).abs() / value;
        println!("  beta {}: C_t {:.12}; worst row {:.12} at {}; reviewed {:.12} at {}; rel. gap {:.2e}; pass {} / reviewed {}", beta, c, best.0, best.1, value, worst_cls, rel, best.0 < 1.0, *value < 1.0);
        check(rel < 1e-9 && (best.0 < 1.0) == (*value < 1.0), "row value and pass/fail");
    }
    println!("checks {} failures {}", checks, fails);
}
