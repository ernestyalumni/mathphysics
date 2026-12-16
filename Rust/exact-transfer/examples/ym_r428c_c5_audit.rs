//! YM-R428c C5a/C5b review (Claude), written from the notes at 6c64d601 and d10328f4.
//! (a) C5a's parity count table by enumeration of face multisets on the periodic 2^3 graph.
//! (b) A binary64 replay of the C5b channel bounds (2)-(4), the endpoint ratio at t=2.3898,
//!     s=0.01, the curvature, and the last passing points on a 0.0025 grid.

fn faces() -> Vec<u32> {
    let mut v = Vec::new();
    for s in 0..8usize { for a in 0..3usize { for b in a + 1..3 {
        let bs = [3 * s + a, 3 * (s ^ (1 << a)) + b, 3 * (s ^ (1 << b)) + a, 3 * s + b];
        v.push(bs.iter().fold(0u32, |m, &x| m | (1 << x)));
    } } }
    v
}

fn counts() {
    let f = faces();
    // loop B_j: the two positive x-bonds at transverse site j = y + 2z (sites v with v>>1 == j)
    let lp = |j: usize| -> u32 { (1u32 << (3 * (2 * j))) | (1u32 << (3 * (2 * j + 1))) };
    let targets = [("empty", 0u32), ("neighbor", lp(0) ^ lp(1)), ("opposite", lp(0) ^ lp(3))];
    for (name, tg) in targets {
        let mut rep2 = 0; let mut strip2 = 0;
        for i in 0..24 { for j in i..24 { if f[i] ^ f[j] == tg { if i == j { rep2 += 1 } else { strip2 += 1 } } } }
        let (mut four, mut two_doubled, mut strip_doubled, mut distinct) = (0, 0, 0, 0);
        for a in 0..24 { for b in a..24 { for c in b..24 { for d in c..24 {
            if f[a] ^ f[b] ^ f[c] ^ f[d] != tg { continue; }
            let mut idx = [a, b, c, d]; idx.sort();
            let mut mult: Vec<usize> = Vec::new();
            let mut k = 0; while k < 4 { let mut m = 1; while k + m < 4 && idx[k + m] == idx[k] { m += 1; } mult.push(m); k += m; }
            mult.sort();
            match mult.as_slice() { [4] => four += 1, [2, 2] => two_doubled += 1, [1, 1, 1, 1] => distinct += 1, _ => strip_doubled += 1 }
        } } } }
        println!("target {name:9}: k=2 repeated {rep2}, strip {strip2}; k=4 single face x4 {four}, two doubled {two_doubled}, strip+doubled (incl. tripled) {strip_doubled}, four distinct {distinct}");
    }
    // moment sums from the stated elementary integrals
    let vac4 = 24.0 / 8.0 + 6.0 * 276.0 / 16.0 + 24.0 * 6.0 / 256.0;
    let loop4 = vac4 + 24.0 * 2.0 / 256.0;
    let nb4 = 2.0 * 22.0 * 12.0 / 64.0 + 2.0 * 2.0 * 4.0 / 32.0;
    let op4 = 8.0 * 24.0 / 256.0;
    println!("E M^4 = {vac4} (1713/16 = {}); E B0^2 M^4 = {loop4} (429/4 = {}); E B0B1 M^4 = {nb4} (35/4); E B0B3 M^4 = {op4} (3/4)", 1713.0 / 16.0, 429.0 / 4.0);
    for (sy, sz) in [(1.0f64, 1.0f64), (1.0, -1.0), (-1.0, -1.0)] {
        let d = sy + sz;
        println!("  channel d={d:+}: m2 = {} , m4 = {}", 6.0 + d * 0.25, loop4 + d * nb4 + sy * sz * op4);
    }
}

fn bessel_ratios(t: f64) -> (f64, f64) {
    // a_1 = I_2/I_1, a_2 = I_3/I_1 by Miller backward recurrence
    let n = 200 + (2.0 * t) as usize;
    let (mut ip1, mut i0) = (0.0f64, 1e-280f64);
    let mut vals = vec![0.0f64; n + 2];
    vals[n] = i0;
    for k in (1..=n).rev() { let im1 = ip1 + (2.0 * k as f64 / t) * i0; ip1 = i0; i0 = im1; vals[k - 1] = i0; if i0 > 1e250 { for v in vals.iter_mut() { *v *= 1e-250; } i0 *= 1e-250; ip1 *= 1e-250; } }
    (vals[2] / vals[1], vals[3] / vals[1])
}

struct Coef { l: f64, u: f64 }

static mut DROP_ODD: bool = false;

fn channel(m2: f64, m4: f64, ws: &[(f64, f64)], rho: f64, s: f64) -> Coef {
    let z = 24.0 * s.abs();
    let (c, sz) = (z.cosh(), z.sinh());
    let f = rho / (1.0 - rho);
    let h: f64 = ws.iter().map(|(p, w)| w * p / (1.0 - p)).sum();
    let g: f64 = ws.iter().map(|(p, w)| w * p / ((1.0 - p) * (1.0 - p))).sum();
    let (e, o) = (f * (c - 1.0), if unsafe { DROP_ODD } { 0.0 } else { f * sz });
    let k = h.sqrt();
    let bb = (f * m4).sqrt();
    let (j, b, fourth) = if z == 0.0 { (0.0, 0.0, 0.0) } else { (bb * (sz - z) / (24.0 * z), bb * (c - 1.0) / (24.0 * z), m4 * (c - 1.0 - z * z / 2.0) / (576.0 * z * z)) };
    let a = k + j;
    assert!(e + o < 1.0);
    let u = m2 / 2.0 + fourth + ((1.0 - e) * (a * a + b * b) + 2.0 * o * a * b) / ((1.0 - e) * (1.0 - e) - o * o);
    let l = (m2 / 2.0).max((m2 / 2.0 + h - 2.0 * k * j) / (1.0 + s * s * g));
    Coef { l, u }
}

struct Decision { guard: bool, lo: f64, hi: f64, sign: bool, three: bool, all: bool }

fn decide(t: f64, s: f64) -> Decision {
    let (a1, c) = bessel_ratios(t);
    let x = a1 * a1;
    let z = 24.0 * s.abs();
    let guard = x * z.exp() < 1.0;
    if !guard { return Decision { guard, lo: f64::NAN, hi: f64::NAN, sign: false, three: false, all: false }; }
    let vac = channel(6.0, 1713.0 / 16.0, &[(x * x, 6.0)], x * x, s);
    let modes: Vec<Coef> = [2.0f64, 0.0, -2.0].iter().map(|&d| {
        let m4 = 429.0 / 4.0 + d * 35.0 / 4.0 + if d == 0.0 { -0.75 } else { 0.75 };
        channel(6.0 + d / 4.0, m4, &[(x * x, 4.0), (x, 0.5 + d / 4.0), (c * x, 1.5)], x, s)
    }).collect();
    let y = s * s;
    let f = modes.iter().map(|m| m.l).fold(f64::MIN, f64::max);
    let g = modes.iter().map(|m| m.u).fold(f64::MIN, f64::max);
    let lo = x * (1.0 + y * f) / (1.0 + y * vac.u);
    let hi = (x * z.exp()).min(x * (1.0 + y * g) / (1.0 + y * vac.l));
    let sign = s != 0.0 && f > vac.u;
    let three = s != 0.0 && modes[0].l > modes[1].u.max(modes[2].u);
    let all = three && modes[1].l > modes[2].u;
    Decision { guard, lo, hi, sign, three, all }
}

fn main() {
    println!("YM-R428c C5a/C5b review (Claude; from the notes at 6c64d601 and d10328f4; binary64)");
    counts();
    let t = 2.3898;
    let (a1, c) = bessel_ratios(t);
    let x = a1 * a1;
    println!("t=2.3898: x = {x:.17}, c = {c:.17}; electric gap -log x = {:.17} (note [1.41820169180732377, ...379])", -x.ln());
    println!("curvature 1/4 + x/(1+x) + 3cx/(2(1-cx)) = {:.17} (note [0.51185762217314242, ...243])", 0.25 + x / (1.0 + x) + 3.0 * c * x / (2.0 * (1.0 - c * x)));
    let dd = decide(t, 0.01);
    println!("t=2.3898, s=0.01: ratio in [{:.17}, {:.17}] (note [0.24216129963082092, 0.24216198263615629]); -log in [{:.17}, {:.17}] (note [1.41814842700388978, 1.41815124745609749])", dd.lo, dd.hi, -dd.hi.ln(), -dd.lo.ln());
    let d8 = decide(8.0, 0.001);
    println!("t=8, s=0.001: gap in [{:.17}, {:.17}] (note [0.39873176473173763, 0.39873179036209063])", -d8.hi.ln(), -d8.lo.ln());
    let table: [(f64, [f64; 3]); 14] = [(0.352, [0.2, 0.15, 0.125]), (0.545, [0.15, 0.15, 0.125]), (0.6, [0.15, 0.15, 0.1]), (1.0, [0.1, 0.1, 0.08]), (2.04, [0.06, 0.06, 0.045]), (2.27, [0.06, 0.06, 0.0375]), (2.37, [0.0575, 0.0575, 0.0375]), (2.3898, [0.0575, 0.0575, 0.035]), (2.4734, [0.055, 0.055, 0.035]), (2.6, [0.0525, 0.0525, 0.0325]), (3.0, [0.045, 0.045, 0.0275]), (4.0, [0.0325, 0.0325, 0.0175]), (6.0, [0.0225, 0.0225, 0.01]), (8.0, [0.015, 0.015, 0.005])];
    for (t, note) in table {
        let grid: Vec<f64> = (1..=120).map(|k| k as f64 * 0.0025).collect();
        let last = |pred: &dyn Fn(&Decision) -> bool| -> f64 { grid.iter().copied().take_while(|&s| pred(&decide(t, s))).last().unwrap_or(0.0) };
        let got = [last(&|d| d.guard), last(&|d| d.guard && d.sign), last(&|d| d.guard && d.all)];
        let consistent = (0..3).all(|i| got[i] >= note[i] - 1e-12);
        let _ = ();
        println!("t={t:<6}: last passing on the 0.0025 grid: guard {:.4}, sign {:.4}, all branches {:.4}; note {:?}; note's endpoint passes here: {consistent}", got[0], got[1], got[2], note);
    }

    let reg: Vec<f64> = [1, 10, 100, 300, 500, 750, 1000, 1250, 1500, 1750, 2000, 2250, 2500, 2750, 3000, 3250, 3500, 3750, 4000, 4250, 4500, 4750, 5000, 5250, 5500, 5750, 6000, 7000, 8000, 9000, 10000, 12500, 15000, 17500, 20000].iter().map(|&i| i as f64 / 100000.0).collect();
    let ts = [0.352, 0.545, 0.6, 1.0, 2.04, 2.27, 2.37, 2.3898, 2.4734, 2.6, 3.0, 4.0, 6.0, 8.0];
    let fails: usize = ts.iter().map(|&t| reg.iter().filter(|&&s| !decide(t, s).guard).count()).sum();
    println!("registered grid: {} fixtures including s=0; guard failures {fails} (note 145), admitted {} (note 359)", ts.len() * (reg.len() + 1), ts.len() * (reg.len() + 1) - fails);
    let keep = decide(2.3898, 0.01);
    unsafe { DROP_ODD = true; }
    let bad = decide(2.3898, 0.01);
    let bad_all = { let grid: Vec<f64> = (1..=40).map(|k| k as f64 * 0.0025).collect(); grid.iter().copied().take_while(|&s| { let d = decide(2.3898, s); d.guard && d.all }).last().unwrap_or(0.0) };
    unsafe { DROP_ODD = false; }
    println!("negative control (off-diagonal parity block dropped, O=0) at t=2.3898, s=0.01: upper ratio {:.17} instead of {:.17}; all-branch endpoint on the 0.0025 grid becomes {bad_all:.4} instead of 0.0350", bad.hi, keep.hi);
}
