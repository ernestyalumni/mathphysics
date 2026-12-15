//! YM-R428c H review (Claude), written from the note at 7f3a9214 without reading either reader.
//! (a) Geometry of section 3 on the boxes (p,2p,2p,2p) and (2p)^4 for p = 2, 3: for every face P,
//!     with time chosen along a length >= 4 axis of its plane, the two opposite links of P (the
//!     ones lying in single time slices) share no other face, and each has exactly five other
//!     incident faces, each using the link once. Negative control: with time along a length-two
//!     axis the two links share a second face.
//! (b) Binary64 replay of the cutoff bounds H0, H1, H2 and their first passing caps.

fn geometry(sides: [usize; 4]) {
    let n: usize = sides.iter().product();
    let idx = |c: [usize; 4]| -> usize { c[0] + sides[0] * (c[1] + sides[1] * (c[2] + sides[2] * c[3])) };
    let co = |mut v: usize| -> [usize; 4] { let mut c = [0; 4]; for k in 0..4 { c[k] = v % sides[k]; v /= sides[k]; } c };
    let shift = |c: [usize; 4], a: usize| -> [usize; 4] { let mut d = c; d[a] = (d[a] + 1) % sides[a]; d };
    let link = |c: [usize; 4], a: usize| -> usize { 4 * idx(c) + a };
    // faces: (base, a, b) with a < b; links in order: (c,a), (c+a,b), (c+b,a), (c,b)
    let mut faces: Vec<(usize, usize, usize, [usize; 4])> = Vec::new();
    for v in 0..n { let c = co(v); for a in 0..4 { for b in a + 1..4 {
        faces.push((v, a, b, [link(c, a), link(shift(c, a), b), link(shift(c, b), a), link(c, b)]));
    } } }
    let mut inc: Vec<Vec<usize>> = vec![vec![]; 4 * n];
    for (fi, f) in faces.iter().enumerate() { for &l in &f.3 { inc[l].push(fi); } }
    let (mut ok, mut bad, mut neg_shared, mut neg_tested) = (0usize, 0usize, 0usize, 0usize);
    for (fi, &(_v, a, b, ls)) in faces.iter().enumerate() {
        for (time, other) in [(a, b), (b, a)] {
            // the two links of P along `other` lie in single time slices
            let (l1, l2) = if other == a { (ls[0], ls[2]) } else { (ls[3], ls[1]) };
            let shared = inc[l1].iter().filter(|&&g| g != fi && inc[l2].contains(&g)).count();
            let five = [l1, l2].iter().all(|&l| {
                let others: Vec<usize> = inc[l].iter().copied().filter(|&g| g != fi).collect();
                let distinct = { let mut s = others.clone(); s.sort(); s.dedup(); s.len() };
                others.len() == 5 && distinct == 5
            });
            if sides[time] >= 4 { if shared == 0 && five { ok += 1 } else { bad += 1 } }
            if sides[time] == 2 { neg_tested += 1; if shared > 0 { neg_shared += 1 } }
        }
    }
    let every_face_has_long_axis = faces.iter().all(|&(_, a, b, _)| sides[a] >= 4 || sides[b] >= 4);
    println!("box {:?}: {} faces; every face has a long axis: {}; long-time checks passed {ok}, failed {bad}; time-two negative control: {neg_shared} of {neg_tested} share a second face",
        sides, faces.len(), every_face_has_long_axis);
}

/// a_i(x) = I_{i+1}(x)/I_1(x) for i = 0..=imax by Miller backward recurrence.
fn ratios(x: f64, imax: usize) -> Vec<f64> {
    if x == 0.0 { let mut v = vec![0.0; imax + 1]; v[0] = 1.0; return v; }
    let start = imax + 200 + (2.0 * x) as usize;
    let mut i_next = 0.0f64; // I_{start+1}
    let mut i_cur = 1e-300f64; // I_start
    let mut vals = vec![0.0f64; start + 2];
    vals[start] = i_cur;
    for j in (1..=start).rev() {
        let i_prev = i_next + (2.0 * j as f64 / x) * i_cur; // I_{j-1}
        i_next = i_cur; i_cur = i_prev;
        vals[j - 1] = i_cur;
        if i_cur > 1e250 { for v in vals.iter_mut() { *v *= 1e-250; } i_cur *= 1e-250; i_next *= 1e-250; }
    }
    (0..=imax).map(|i| vals[i + 1] / vals[1]).collect()
}

fn bessel_i1(x: f64) -> f64 { let mut t = x / 2.0; let mut s = t; for k in 1..200 { t *= (x / 2.0) * (x / 2.0) / (k as f64 * (k + 1) as f64); s += t; } s }

struct Bounds { eta: f64, h0: f64, vac: f64, h1: f64, h2: f64 }

fn bounds(p: usize, b: f64, k: usize) -> Bounds {
    let q = 1e45f64;
    let ab = ratios(b, 400);
    let a5 = ratios(5.0 * b, 400);
    let d2 = |i: usize| ((i + 1) * (i + 1)) as f64;
    let a: f64 = (k + 1..=400).map(|i| d2(i) * ab[i]).sum();
    let bb = a5[k + 1].min(1.0);
    let c = if b == 0.0 { 1.0 } else { b.exp() * 2.0 * bessel_i1(b) / b };
    let dk: f64 = (0..=k).map(d2).sum();
    let r = if b == 0.0 { 0.0 } else { (dk - 1.0) / q };
    let eta = c * (a + r);
    let pf = p as f64;
    let b1 = if eta < 1.0 { (1.0f64).min((bb + (1.0 + eta).powi(5) - 1.0) / (1.0 - eta).powi(5)) } else { f64::NAN };
    let y = 48.0 * pf.powi(4) * a * bb * bb;
    let e = 24.0 * pf.powi(3);
    Bounds { eta, h0: if y < 1.0 { y / (1.0 - y) } else { f64::INFINITY }, vac: e * a * bb * bb,
             h1: if eta < 1.0 { 96.0 * pf.powi(4) * (a + r) } else { f64::INFINITY },
             h2: if eta < 1.0 { 96.0 * pf.powi(4) * (a * b1 * b1 + r) } else { f64::INFINITY } }
}

fn first_cap(p: usize, b: f64, target: f64, pick: fn(&Bounds) -> f64) -> usize {
    (0..300).find(|&k| pick(&bounds(p, b, k)) <= target).unwrap()
}

fn main() {
    println!("YM-R428c H review controls and replay (Claude; from the note at 7f3a9214; binary64)");
    for p in [2usize, 3] { geometry([p, 2 * p, 2 * p, 2 * p]); geometry([2 * p; 4]); }
    // tilt monotonicity at arbitrary spin: a_i(x) nonincreasing in i and nondecreasing in x
    let mut mono_ok = true;
    let xs: Vec<f64> = (0..=80).map(|k| k as f64 * 0.25).collect();
    let tab: Vec<Vec<f64>> = xs.iter().map(|&x| ratios(x, 60)).collect();
    for (ix, row) in tab.iter().enumerate() { for i in 0..60 { if row[i + 1] > row[i] * (1.0 + 1e-12) { mono_ok = false; } if ix > 0 && row[i] + 1e-15 < tab[ix - 1][i] { mono_ok = false; } } }
    println!("a_i(x) nonincreasing in i, nondecreasing in x on x = 0..20, i <= 60: {mono_ok}");
    // sum rule f(I) and f(-I)
    for b in [0.545f64, 2.3898, 8.0] {
        let ab = ratios(b, 400);
        let s_id: f64 = (0..=400).map(|i| ((i + 1) * (i + 1)) as f64 * ab[i]).sum();
        let s_neg: f64 = (0..=400).map(|i| if i % 2 == 0 { 1.0 } else { -1.0 } * ((i + 1) * (i + 1)) as f64 * ab[i]).sum();
        let c = b.exp() * 2.0 * bessel_i1(b) / b;
        println!("b={b}: sum d^2 a = {s_id:.12e} vs e^b/c = {:.12e}; alternating sum = {s_neg:.12e} vs 1/C = {:.12e}", b.exp() / (2.0 * bessel_i1(b) / b), 1.0 / c);
    }
    println!("p=6, b=2.3898, H2 at K=8..11 (note: 0.008500, 0.000116, 1.861e-6, 2.846e-8):");
    for k in 8..=11 { let bd = bounds(6, 2.3898, k); println!("  K={k}: H2 {:.6e}  (eta {:.3e}; H0 vacuum relative {:.4e})", bd.h2, bd.eta, bd.vac); }
    let rows: [(usize, f64, [usize; 5]); 16] = [
        (4, 2.04, [7, 11, 8, 9, 12]), (6, 2.27, [8, 12, 9, 10, 12]), (8, 2.37, [9, 13, 9, 11, 13]), (16, 2.60, [10, 14, 10, 12, 14]),
        (32, 3.0, [11, 16, 12, 14, 16]), (64, 4.0, [14, 20, 14, 16, 19]), (6, 2.3898, [8, 12, 9, 11, 13]), (8, 2.4734, [9, 13, 9, 11, 13]),
        (2, 0.352, [2, 5, 3, 4, 5]), (2, 0.545, [3, 6, 3, 5, 6]), (2, 0.600, [3, 6, 4, 5, 6]), (2, 1.0, [4, 7, 5, 6, 8]),
        (2, 2.3898, [7, 10, 8, 10, 12]), (16, 4.0, [12, 17, 13, 15, 17]), (64, 6.0, [17, 23, 18, 20, 22]), (128, 8.0, [21, 28, 22, 24, 27]),
    ];
    let mut mismatches = 0;
    for (p, b, note) in rows {
        let got = [first_cap(p, b, 1.0 / 360.0, |x| x.h0), first_cap(p, b, 1.0 / 360.0, |x| x.h1), first_cap(p, b, 1.0 / 360.0, |x| x.h2),
                   first_cap(p, b, 1e-6, |x| x.h2), first_cap(p, b, 1e-10, |x| x.h2)];
        let same = got == note;
        if !same { mismatches += 1; }
        println!("p={p:3} b={b:<6}: caps H0,H1,H2,H2@1e-6,H2@1e-10 = {:?}  note {:?}  {}", got, note, if same { "match" } else { "MISMATCH" });
    }
    println!("table rows with a mismatch: {mismatches} of {}", rows.len());
}
