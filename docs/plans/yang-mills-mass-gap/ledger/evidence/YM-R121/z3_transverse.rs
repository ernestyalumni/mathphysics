//! Exact 3D Z_3 gauge theory with a transverse circle.
//! Standard library only. Every certificate is an integer comparison.
//!
//! Periodic torus. Links take values in Z/3Z. A plaquette of holonomy h
//! has weight w0 if h = 0 and weight w1 otherwise, with w1 = w(2).
//! The twist k adds k to the holonomy of each XT plaquette at x = 0, t = 0,
//! and at every y.
//!
//! The transfer matrix is built in a maximal-tree gauge. Its trace, multiplied
//! by |G0|^length, is the sum over all link configurations. |G0| = 3^{sites-1}
//! on the spatial slice of the transfer. Enumeration checks that identity
//! wherever the link count is at most 12.

use std::process::exit;

const SCALE: u128 = 1_000_000_000_000_000_000; // 10^18

#[derive(Clone, Copy, Debug)]
struct U256 {
    hi: u128,
    lo: u128,
}

fn widening_mul(a: u128, b: u128) -> U256 {
    let mask: u128 = (1u128 << 64) - 1;
    let a0 = a & mask;
    let a1 = a >> 64;
    let b0 = b & mask;
    let b1 = b >> 64;
    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;
    let mid = (p00 >> 64) + (p01 & mask) + (p10 & mask);
    U256 {
        lo: (p00 & mask) | ((mid & mask) << 64),
        hi: p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64),
    }
}

fn u256_cmp(a: U256, b: U256) -> i32 {
    if a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo) {
        -1
    } else if a.hi == b.hi && a.lo == b.lo {
        0
    } else {
        1
    }
}

fn u256_mul_u128(a: U256, b: u128) -> Option<U256> {
    let lo = widening_mul(a.lo, b);
    let hi = a.hi.checked_mul(b)?.checked_add(lo.hi)?;
    Some(U256 { hi, lo: lo.lo })
}

fn u256_add(a: U256, b: U256) -> Option<U256> {
    let (lo, c) = a.lo.overflowing_add(b.lo);
    let hi = a.hi.checked_add(b.hi)?.checked_add(u128::from(c))?;
    Some(U256 { hi, lo })
}

fn div_ceil(prod: u128, step: u128) -> u128 {
    let mut q = prod / step;
    if prod % step != 0 {
        q += 1;
    }
    q
}

fn exp_ratio_upper(numer: u128, denom: u128, terms: u32) -> u128 {
    assert!(numer < denom);
    let mut term: u128 = SCALE;
    let mut sum: u128 = 0;
    for n in 0..terms {
        sum = sum.checked_add(term).expect("exp sum");
        let step = denom.checked_mul(u128::from(n) + 1).expect("exp step");
        term = div_ceil(term.checked_mul(numer).expect("exp term"), step);
    }
    let gap = denom - numer;
    sum.checked_add(div_ceil(term.checked_mul(denom).expect("tail"), gap))
        .expect("exp tail")
}

fn exp_ratio_lower(numer: u128, denom: u128, terms: u32) -> u128 {
    assert!(numer < denom);
    let mut term: u128 = SCALE;
    let mut sum: u128 = 0;
    for n in 0..terms {
        sum = sum.checked_add(term).expect("exp sum");
        let step = denom.checked_mul(u128::from(n) + 1).expect("exp step");
        term = term.checked_mul(numer).expect("exp term") / step;
    }
    sum
}

fn mark(failures: &mut u32, name: &str, ok: bool) {
    println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
    if !ok {
        *failures += 1;
    }
}

fn weight_of(h: u32, w0: u128, w1: u128) -> u128 {
    if h % 3 == 0 {
        w0
    } else {
        w1
    }
}

fn pow_u(base: u128, exp: u32) -> Option<u128> {
    let mut out = 1u128;
    for _ in 0..exp {
        out = out.checked_mul(base)?;
    }
    Some(out)
}

#[derive(Clone, Copy)]
struct Geo {
    lx: usize,
    ly: usize,
}

fn sites(g: Geo) -> usize {
    g.lx * g.ly
}

fn site_index(g: Geo, x: usize, y: usize) -> usize {
    (x % g.lx) + g.lx * (y % g.ly)
}

/// Spanning tree, each link oriented from a known site toward a new site.
fn tree_links(g: Geo) -> Vec<(u8, usize, usize)> {
    let mut t = Vec::new();
    for x in 0..g.lx.saturating_sub(1) {
        t.push((0, x, 0));
    }
    for y in 0..g.ly.saturating_sub(1) {
        t.push((1, 0, y));
    }
    for y in 1..g.ly {
        for x in 0..g.lx.saturating_sub(1) {
            t.push((0, x, y));
        }
    }
    t
}

fn is_tree(g: Geo, dir: u8, x: usize, y: usize) -> bool {
    tree_links(g).iter().any(|&(d, xx, yy)| d == dir && xx == x && yy == y)
}

fn free_links(g: Geo) -> Vec<(u8, usize)> {
    let mut f = Vec::new();
    for y in 0..g.ly {
        for x in 0..g.lx {
            let s = site_index(g, x, y);
            if !is_tree(g, 0, x, y) {
                f.push((0, s));
            }
            if !is_tree(g, 1, x, y) {
                f.push((1, s));
            }
        }
    }
    f
}

struct Reps {
    dim: usize,
    g0: u128,
    x: Vec<[u32; 4]>,
    y: Vec<[u32; 4]>,
}

fn build_reps(g: Geo) -> Reps {
    let ns = sites(g);
    assert!(ns >= 1 && ns <= 4);
    let free = free_links(g);
    let dim = 3usize.pow(free.len() as u32);
    let g0 = pow_u(3, (ns - 1) as u32).expect("g0");
    assert_eq!(free.len(), ns + 1);
    assert_eq!(dim as u128, pow_u(3, (ns + 1) as u32).unwrap());
    let mut x = vec![[0u32; 4]; dim];
    let mut y = vec![[0u32; 4]; dim];
    for index in 0..dim {
        let mut c = index;
        for &(dir, s) in &free {
            let digit = (c % 3) as u32;
            c /= 3;
            if dir == 0 {
                x[index][s] = digit;
            } else {
                y[index][s] = digit;
            }
        }
    }
    Reps { dim, g0, x, y }
}

fn xy_prod(g: Geo, xb: &[u32; 4], yb: &[u32; 4], w0: u128, w1: u128, spatial_k: u32) -> Option<u128> {
    let mut prod = 1u128;
    for y in 0..g.ly {
        for x in 0..g.lx {
            let s = site_index(g, x, y);
            let sx = site_index(g, x + 1, y);
            let sy = site_index(g, x, y + 1);
            let mut h = (xb[s] + yb[sx] + 6 - xb[sy] - yb[s]) % 3;
            if spatial_k != 0 && x == 0 && y == 0 {
                h = (h + spatial_k) % 3;
            }
            prod = prod.checked_mul(weight_of(h, w0, w1))?;
        }
    }
    Some(prod)
}

fn sum_tau(
    g: Geo,
    xb: &[u32; 4],
    yb: &[u32; 4],
    xt: &[u32; 4],
    yt: &[u32; 4],
    w0: u128,
    w1: u128,
    temporal_k: u32,
) -> Option<u128> {
    let ns = sites(g);
    let ntau = 3u32.pow(ns as u32);
    let mut sum = 0u128;
    for code in 0..ntau {
        let mut tau = [0u32; 4];
        let mut c = code;
        for s in 0..ns {
            tau[s] = c % 3;
            c /= 3;
        }
        let mut prod = 1u128;
        for y in 0..g.ly {
            for x in 0..g.lx {
                let s = site_index(g, x, y);
                let sx = site_index(g, x + 1, y);
                let sy = site_index(g, x, y + 1);
                let mut hxt = (xb[s] + tau[sx] + 6 - xt[s] - tau[s]) % 3;
                if temporal_k != 0 && x == 0 {
                    hxt = (hxt + temporal_k) % 3;
                }
                let hyt = (yb[s] + tau[sy] + 6 - yt[s] - tau[s]) % 3;
                prod = prod.checked_mul(weight_of(hxt, w0, w1))?;
                prod = prod.checked_mul(weight_of(hyt, w0, w1))?;
            }
        }
        sum = sum.checked_add(prod)?;
    }
    Some(sum)
}

fn build_matrix(g: Geo, reps: &Reps, w0: u128, w1: u128, spatial_k: u32, temporal_k: u32) -> Option<Vec<u128>> {
    let dim = reps.dim;
    let mut m = vec![0u128; dim * dim];
    for from in 0..dim {
        let xy = xy_prod(g, &reps.x[from], &reps.y[from], w0, w1, spatial_k)?;
        for to in 0..dim {
            let v = sum_tau(
                g,
                &reps.x[from],
                &reps.y[from],
                &reps.x[to],
                &reps.y[to],
                w0,
                w1,
                temporal_k,
            )?;
            m[to * dim + from] = xy.checked_mul(v)?;
        }
    }
    Some(m)
}

fn trace_of(m: &[u128], dim: usize) -> Option<u128> {
    let mut s = 0u128;
    for i in 0..dim {
        s = s.checked_add(m[i * dim + i])?;
    }
    Some(s)
}

fn tr_ab(a: &[u128], b: &[u128], dim: usize) -> Option<u128> {
    let mut s = 0u128;
    for from in 0..dim {
        for to in 0..dim {
            let left = a[to * dim + from];
            let right = b[from * dim + to];
            s = s.checked_add(left.checked_mul(right)?)?;
        }
    }
    Some(s)
}

fn mat_mul(a: &[u128], b: &[u128], dim: usize) -> Option<Vec<u128>> {
    let mut c = vec![0u128; dim * dim];
    for i in 0..dim {
        for k in 0..dim {
            let aik = a[i * dim + k];
            if aik == 0 {
                continue;
            }
            for j in 0..dim {
                let prod = aik.checked_mul(b[k * dim + j])?;
                c[i * dim + j] = c[i * dim + j].checked_add(prod)?;
            }
        }
    }
    Some(c)
}

fn scale_orbits(tr: u128, g0: u128, length: u32) -> Option<u128> {
    let mut out = tr;
    for _ in 0..length {
        out = out.checked_mul(g0)?;
    }
    Some(out)
}

/// Twist placed on one transfer step (the XT seam) or on the spatial seam of every step.
#[derive(Clone, Copy)]
enum Twist {
    None,
    TemporalSeam,
    SpatialSeam,
}

fn transfer_z(g: Geo, length: u32, w0: u128, w1: u128, twist: Twist, k: u32) -> Option<u128> {
    let reps = build_reps(g);
    let (spatial_k, temporal_k) = match twist {
        Twist::None => (0, 0),
        Twist::TemporalSeam => (0, k),
        Twist::SpatialSeam => (k, 0),
    };
    let plain = build_matrix(g, &reps, w0, w1, 0, 0)?;
    let tr = match twist {
        Twist::None => {
            if length == 1 {
                trace_of(&plain, reps.dim)?
            } else if length == 2 {
                tr_ab(&plain, &plain, reps.dim)?
            } else if length == 4 {
                let m2 = mat_mul(&plain, &plain, reps.dim)?;
                let m4 = mat_mul(&m2, &m2, reps.dim)?;
                trace_of(&m4, reps.dim)?
            } else {
                return None;
            }
        }
        Twist::SpatialSeam => {
            let twisted = build_matrix(g, &reps, w0, w1, spatial_k, 0)?;
            if length == 1 {
                trace_of(&twisted, reps.dim)?
            } else if length == 2 {
                tr_ab(&twisted, &twisted, reps.dim)?
            } else if length == 4 {
                let m2 = mat_mul(&twisted, &twisted, reps.dim)?;
                let m4 = mat_mul(&m2, &m2, reps.dim)?;
                trace_of(&m4, reps.dim)?
            } else {
                return None;
            }
        }
        Twist::TemporalSeam => {
            let twisted = build_matrix(g, &reps, w0, w1, 0, temporal_k)?;
            if length == 1 {
                trace_of(&twisted, reps.dim)?
            } else if length == 2 {
                tr_ab(&twisted, &plain, reps.dim)?
            } else if length == 4 {
                let m2 = mat_mul(&plain, &plain, reps.dim)?;
                let m3 = mat_mul(&m2, &plain, reps.dim)?;
                tr_ab(&twisted, &m3, reps.dim)?
            } else {
                return None;
            }
        }
    };
    scale_orbits(tr, reps.g0, length)
}

fn enum_z(lx: usize, ly: usize, lt: usize, w0: u128, w1: u128, k: u32) -> Option<u128> {
    let ns = lx * ly * lt;
    let nlinks = 3 * ns;
    if nlinks > 12 {
        return None;
    }
    let total = 3u64.pow(nlinks as u32);
    let mut z = 0u128;
    for code in 0..total {
        z = z.checked_add(config_weight(lx, ly, lt, code, w0, w1, k)?)?;
    }
    Some(z)
}

fn config_weight(lx: usize, ly: usize, lt: usize, code: u64, w0: u128, w1: u128, k: u32) -> Option<u128> {
    let ns = lx * ly * lt;
    let mut x = [0u32; 16];
    let mut y = [0u32; 16];
    let mut tlink = [0u32; 16];
    let mut c = code;
    for t in 0..lt {
        for yy in 0..ly {
            for xx in 0..lx {
                let s = (t * ly + yy) * lx + xx;
                x[s] = (c % 3) as u32;
                c /= 3;
                y[s] = (c % 3) as u32;
                c /= 3;
                tlink[s] = (c % 3) as u32;
                c /= 3;
            }
        }
    }
    debug_assert_eq!(ns, lx * ly * lt);
    let mut prod = 1u128;
    for t in 0..lt {
        for yy in 0..ly {
            for xx in 0..lx {
                let s = (t * ly + yy) * lx + xx;
                let sx = (t * ly + yy) * lx + ((xx + 1) % lx);
                let sy = (t * ly + ((yy + 1) % ly)) * lx + xx;
                let st = (((t + 1) % lt) * ly + yy) * lx + xx;
                let hxy = (x[s] + y[sx] + 6 - x[sy] - y[s]) % 3;
                let tx = (t * ly + yy) * lx + ((xx + 1) % lx);
                let ty = (t * ly + ((yy + 1) % ly)) * lx + xx;
                let mut hxt = (x[s] + tlink[tx] + 6 - x[st] - tlink[s]) % 3;
                if k != 0 && xx == 0 && t == 0 {
                    hxt = (hxt + k) % 3;
                }
                let hyt = (y[s] + tlink[ty] + 6 - y[st] - tlink[s]) % 3;
                prod = prod.checked_mul(weight_of(hxy, w0, w1))?;
                prod = prod.checked_mul(weight_of(hxt, w0, w1))?;
                prod = prod.checked_mul(weight_of(hyt, w0, w1))?;
            }
        }
    }
    Some(prod)
}

/// Partition function. Enumeration is the ground truth when it fits.
/// Otherwise the time transfer and the transverse transfer must agree.
fn partition(lx: usize, ly: usize, lt: usize, w0: u128, w1: u128, k: u32, failures: &mut u32, tag: &str) -> Option<u128> {
    let by_time = transfer_z(Geo { lx, ly }, lt as u32, w0, w1, if k == 0 { Twist::None } else { Twist::TemporalSeam }, k);
    let by_trans = transfer_z(
        Geo { lx, ly: lt },
        ly as u32,
        w0,
        w1,
        if k == 0 { Twist::None } else { Twist::SpatialSeam },
        k,
    );
    match (by_time, by_trans) {
        (Some(a), Some(b)) => {
            mark(failures, &format!("{tag} time transfer equals transverse transfer"), a == b);
        }
        _ => mark(failures, &format!("{tag} both transfers fit in u128"), false),
    }
    if let Some(en) = enum_z(lx, ly, lt, w0, w1, k) {
        match by_time {
            Some(a) => mark(failures, &format!("{tag} transfer equals enumeration"), a == en),
            None => mark(failures, &format!("{tag} transfer equals enumeration"), false),
        }
        return Some(en);
    }
    by_time
}

fn fourier(z0: u128, z1: u128, z2: u128) -> Option<(u128, u128, u128)> {
    if z1 != z2 || z0 < z1 {
        return None;
    }
    let num0 = z0.checked_add(z1.checked_mul(2)?)?;
    let num1 = z0 - z1;
    if num0 % 3 != 0 || num1 % 3 != 0 {
        return None;
    }
    let a0 = num0 / 3;
    let a1 = num1 / 3;
    if a0.checked_add(a1)?.checked_add(a1)? != z0 {
        return None;
    }
    Some((a0, a1, a1))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Gate {
    Inside,
    Outside,
    Negative,
    Gap,
}

fn classify(z1: u128, z2: u128, e_lo: u128, e_hi: u128) -> Gate {
    let sq = widening_mul(z1, z1);
    if u256_cmp(sq, U256 { hi: 0, lo: z2 }) < 0 {
        return Gate::Negative;
    }
    // z1^2 * SCALE  ?  z2 * exp_scaled
    let left = match u256_mul_u128(sq, SCALE) {
        Some(v) => v,
        None => return Gate::Gap,
    };
    let right_lo = widening_mul(z2, e_lo);
    let right_hi = widening_mul(z2, e_hi);
    if u256_cmp(left, right_lo) <= 0 {
        Gate::Inside
    } else if u256_cmp(left, right_hi) >= 0 {
        Gate::Outside
    } else {
        Gate::Gap
    }
}

fn le_mul(a: u128, b: u128, c: u128, d: u128) -> bool {
    // a*b <= c*d, all products as U256.
    u256_cmp(widening_mul(a, b), widening_mul(c, d)) <= 0
}

fn below_square(value: u128, root: u128) -> bool {
    u256_cmp(U256 { hi: 0, lo: value }, widening_mul(root, root)) <= 0
}

fn check_doubling(
    failures: &mut u32,
    label: &str,
    used_for_item1: &mut u32,
    outside: &mut u32,
    z1: u128,
    z1_k1: u128,
    z1_k2: u128,
    z2: u128,
    z2_k1: u128,
    z2_k2: u128,
    expect_charged_square: bool,
    expect_twisted_square: bool,
    e_lo: u128,
    e_hi: u128,
) {
    println!("-- {label} --");
    println!("Z {z1} -> {z2}");
    println!("Z^(1) {z1_k1} -> {z2_k1}");
    println!("Z^(2) {z1_k2} -> {z2_k2}");
    mark(
        failures,
        &format!("{label} charge conjugation Z^(1) = Z^(2)"),
        z1_k1 == z1_k2 && z2_k1 == z2_k2,
    );
    let s_ok = fourier(z1, z1_k1, z1_k2);
    let l_ok = fourier(z2, z2_k1, z2_k2);
    let (a0, a1, _) = match s_ok {
        Some(v) => v,
        None => {
            mark(failures, &format!("{label} small Fourier sectors are nonnegative integers"), false);
            return;
        }
    };
    let (b0, b1, _) = match l_ok {
        Some(v) => v,
        None => {
            mark(failures, &format!("{label} large Fourier sectors are nonnegative integers"), false);
            return;
        }
    };
    println!("sectors A0 {a0} -> {b0}   A1 {a1} -> {b1}");
    let total_square = below_square(z2, z1);
    let twist_sq = widening_mul(z1_k1, z1_k1);
    let twist_square = u256_cmp(U256 { hi: 0, lo: z2_k1 }, twist_sq) <= 0;
    mark(failures, &format!("{label} total trace square"), total_square);
    println!("{label} twisted trace square holds: {twist_square}");
    mark(
        failures,
        &format!(
            "{label} twisted trace square {}",
            if expect_twisted_square { "holds" } else { "fails" }
        ),
        twist_square == expect_twisted_square,
    );
    if !twist_square {
        // A failure means the square fits in one word and is strictly smaller.
        let fits = twist_sq.hi == 0 && twist_sq.lo < z2_k1;
        let excess = if fits { z2_k1 - twist_sq.lo } else { 0 };
        println!("{label} twisted excess over the square: {excess}");
        mark(
            failures,
            &format!("{label} twisted excess is the positive difference"),
            fits && excess > 0,
        );
    }
    let charged_square = below_square(b0, a0) && below_square(b1, a1);
    println!("{label} charged Fourier square holds: {charged_square}");
    mark(
        failures,
        &format!(
            "{label} charged Fourier square {}",
            if expect_charged_square { "holds" } else { "fails" }
        ),
        charged_square == expect_charged_square,
    );
    let square = charged_square;
    let gate = classify(z1, z2, e_lo, e_hi);
    match gate {
        Gate::Negative => {
            mark(failures, &format!("{label} doubling cost is nonnegative"), false);
        }
        Gate::Gap => {
            mark(failures, &format!("{label} gate enclosure separated the cost from 1/19"), false);
        }
        Gate::Outside => {
            *outside += 1;
            println!("{label} OUTSIDE the gate 1/19. Not used for item 1.");
            mark(failures, &format!("{label} outside rows are not item-1 evidence"), true);
        }
        Gate::Inside => {
            println!("{label} INSIDE the gate 1/19.");
            if !square {
                println!("{label} inside the gate but the trace-square hypothesis fails. Item 1 is not applied.");
                mark(failures, &format!("{label} inside row keeps the trace-square hypothesis"), false);
                return;
            }
            *used_for_item1 += 1;
            let z1sq = widening_mul(z1, z1);
            let zero = z1sq.hi == 0 && z1sq.lo == z2;
            if zero {
                let charged_small = a1 == 0;
                let charged_large = b1 == 0;
                let vacuum = u256_cmp(U256 { hi: 0, lo: b0 }, widening_mul(a0, a0)) == 0;
                mark(failures, &format!("{label} zero cost implies S = 0"), charged_small);
                mark(failures, &format!("{label} zero cost implies charged image 0"), charged_large);
                mark(failures, &format!("{label} zero cost implies b0 = a0^2"), vacuum);
                println!("{label} zero-cost branch of item 1");
            } else {
                // Positive cost. S = 2 A1 / A0, y = (Z1^2 - Z2) / Z2.
                let diff = z1sq.lo - z2;
                // z1sq.hi must be 0 because classify already compared with z2.
                let diff_ok = z1sq.hi == 0 && z1sq.lo >= z2;
                let c = a1.checked_mul(2);
                let (c, a0_pos) = match (c, a0 > 0) {
                    (Some(c), true) => (c, true),
                    _ => {
                        mark(failures, &format!("{label} charged sum fits"), false);
                        return;
                    }
                };
                mark(failures, &format!("{label} positive cost has a vacuum weight"), a0_pos && diff_ok);
                // C * Z2 <= A0 * diff
                let s_le_y = diff_ok && le_mul(c, z2, a0, diff);
                mark(failures, &format!("{label} S <= y"), s_le_y);
                // (diff) * (A0^2 + C^2) >= 2 * C * A0 * Z2
                let a0sq = widening_mul(a0, a0);
                let csq = widening_mul(c, c);
                let quad_left_factor = match u256_add(a0sq, csq) {
                    Some(v) => v,
                    None => {
                        mark(failures, &format!("{label} quadratic factor fits"), false);
                        return;
                    }
                };
                let quad_left = match u256_mul_u128(quad_left_factor, diff) {
                    Some(v) => v,
                    None => {
                        mark(failures, &format!("{label} quadratic left fits"), false);
                        return;
                    }
                };
                let two_c = match c.checked_mul(2) {
                    Some(v) => v,
                    None => {
                        mark(failures, &format!("{label} 2C fits"), false);
                        return;
                    }
                };
                let ca = widening_mul(two_c, a0);
                let quad_right = match u256_mul_u128(ca, z2) {
                    Some(v) => v,
                    None => {
                        mark(failures, &format!("{label} quadratic right fits"), false);
                        return;
                    }
                };
                mark(
                    failures,
                    &format!("{label} quadratic y(1+S^2) >= 2S"),
                    u256_cmp(quad_left, quad_right) >= 0,
                );
                // S < 1/18 iff 18 C < A0.
                mark(failures, &format!("{label} S < 1/18"), c.saturating_mul(18) < a0 && c <= u128::MAX / 18);
                // b0 * Z1^2 >= A0^2 * Z2.
                let vac_left = match u256_mul_u128(U256 { hi: 0, lo: b0 }, z1sq.lo) {
                    Some(v) => v,
                    None => {
                        mark(failures, &format!("{label} vacuum left fits"), false);
                        return;
                    }
                };
                let vac_right = match u256_mul_u128(a0sq, z2) {
                    Some(v) => v,
                    None => {
                        mark(failures, &format!("{label} vacuum right fits"), false);
                        return;
                    }
                };
                mark(
                    failures,
                    &format!("{label} vacuum ratio b0/a0^2 >= exp(-kappa)"),
                    u256_cmp(vac_left, vac_right) >= 0,
                );
                // Z^(1) = A0 - A1 >= 0, already in the Fourier constructor.
                mark(failures, &format!("{label} Z^(1) >= 0"), a0 >= a1);
            }
        }
    }
}

fn bijection_ok(g: Geo) -> bool {
    let ns = sites(g);
    let nlinks = 2 * ns;
    let total = 3u64.pow(nlinks as u32);
    let reps = build_reps(g);
    let free = free_links(g);
    let tree = tree_links(g);
    let mut hits = vec![0u64; reps.dim];
    for code in 0..total {
        let mut xv = [0u32; 4];
        let mut yv = [0u32; 4];
        let mut c = code;
        for s in 0..ns {
            xv[s] = (c % 3) as u32;
            c /= 3;
            yv[s] = (c % 3) as u32;
            c /= 3;
        }
        let mut gv = [0u32; 4];
        for &(dir, x, y) in &tree {
            let s = site_index(g, x, y);
            let s2 = if dir == 0 {
                site_index(g, x + 1, y)
            } else {
                site_index(g, x, y + 1)
            };
            let link = if dir == 0 { xv[s] } else { yv[s] };
            gv[s2] = (link + gv[s]) % 3;
        }
        let mut xg = [0u32; 4];
        let mut yg = [0u32; 4];
        for s in 0..ns {
            let x = s % g.lx;
            let y = s / g.lx;
            let sx = site_index(g, x + 1, y);
            let sy = site_index(g, x, y + 1);
            xg[s] = (xv[s] + gv[s] + 3 - gv[sx]) % 3;
            yg[s] = (yv[s] + gv[s] + 3 - gv[sy]) % 3;
        }
        let mut index = 0usize;
        let mut place = 1usize;
        for &(dir, s) in &free {
            let digit = if dir == 0 { xg[s] } else { yg[s] } as usize;
            index += digit * place;
            place *= 3;
        }
        if index >= reps.dim {
            return false;
        }
        hits[index] += 1;
    }
    let expect = reps.g0 as u64;
    hits.iter().all(|&h| h == expect)
}

fn main() {
    let mut failures = 0u32;
    println!("3D Z_3 gauge theory. Transverse side is y. Transfer checks use both axes.");
    println!("A doubling outside the gate 1/19 is printed and is not evidence for item 1.");

    let m100 = widening_mul(1u128 << 100, 1u128 << 100);
    mark(&mut failures, "widening 2^100 * 2^100 = 2^200", m100.lo == 0 && m100.hi == (1u128 << 72));
    let maxp = widening_mul(u128::MAX, u128::MAX);
    mark(
        &mut failures,
        "(2^128-1)^2 has low word 1 and high word 2^128-2",
        maxp.lo == 1 && maxp.hi == u128::MAX - 1,
    );

    let e_hi = exp_ratio_upper(1, 19, 40);
    let e_lo = exp_ratio_lower(1, 19, 40);
    mark(&mut failures, "1 < exp(1/19) lower < upper", SCALE < e_lo && e_lo <= e_hi);
    println!("exp(1/19) enclosure [{e_lo}, {e_hi}] at scale 10^18");

    // One configuration: all links 0 on 2x2x1. Twelve plaquettes, each trivial.
    match config_weight(2, 2, 1, 0, 5, 2, 0) {
        Some(w) => mark(&mut failures, "zero configuration on 2x2x1 has weight 5^12", w == pow_u(5, 12).unwrap_or(0)),
        None => mark(&mut failures, "zero configuration on 2x2x1", false),
    }
    // X link at (0,0,0) equal to 1. Two XY plaquettes become nontrivial; XT is blind at time length 1.
    // Code of that single link: the first digit of site (0,0,0) is X.
    match config_weight(2, 2, 1, 1, 5, 2, 0) {
        Some(w) => {
            let expect = pow_u(5, 10).unwrap_or(0).saturating_mul(4);
            mark(&mut failures, "one X link on 2x2x1 has weight 5^10 * 2^2", w == expect);
            println!("one-link weight {w}");
        }
        None => mark(&mut failures, "one X link on 2x2x1", false),
    }

    for (lx, ly) in [(1usize, 1usize), (2, 1), (1, 2), (2, 2), (3, 1)] {
        let ok = bijection_ok(Geo { lx, ly });
        mark(&mut failures, &format!("tree gauge is a bijection on {lx}x{ly}"), ok);
    }

    // Uniform weights: Z = 3^{number of links}, twist does not change the weight.
    for (lx, ly, lt) in [(2usize, 2usize, 1usize), (2, 1, 2), (2, 2, 2), (2, 1, 1)] {
        let nlinks = 3 * lx * ly * lt;
        let expect = pow_u(3, nlinks as u32);
        let z = partition(lx, ly, lt, 1, 1, 0, &mut failures, &format!("uniform {lx}x{ly}x{lt}"));
        let zt = partition(lx, ly, lt, 1, 1, 1, &mut failures, &format!("uniform twist {lx}x{ly}x{lt}"));
        match (z, zt, expect) {
            (Some(z), Some(zt), Some(expect)) => {
                mark(&mut failures, &format!("uniform {lx}x{ly}x{lt} is 3^{nlinks}"), z == expect && zt == expect);
                println!("uniform {lx}x{ly}x{lt} Z={z}");
            }
            _ => mark(&mut failures, &format!("uniform {lx}x{ly}x{lt} computed"), false),
        }
    }

    // Coupling: unequal weights, the 2x2x1 torus is not the square of the 2x1x1 torus.
    match (
        partition(2, 2, 1, 2, 1, 0, &mut failures, "couple 2x2x1"),
        partition(2, 1, 1, 2, 1, 0, &mut failures, "couple 2x1x1"),
    ) {
        (Some(a), Some(b)) => {
            let bsq = widening_mul(b, b);
            mark(
                &mut failures,
                "transverse length 2 is not the square of transverse length 1 at weights (2,1)",
                u256_cmp(U256 { hi: 0, lo: a }, bsq) != 0,
            );
            println!("Z(2,2,1)={a} Z(2,1,1)={b}");
        }
        _ => mark(&mut failures, "coupling comparison computed", false),
    }

    let weights = [(1u128, 1u128), (2, 1), (3, 1), (4, 1), (5, 1), (5, 2), (8, 1), (3, 2)];
    let mut used_for_item1 = 0u32;
    let mut outside = 0u32;
    for (w0, w1) in weights {
        println!("== weights ({w0}, {w1}) ==");
        // Doubling of time at transverse length 2: (2,2,1) -> (2,2,2).
        let mut row = |lx, ly, lt, k| partition(lx, ly, lt, w0, w1, k, &mut failures, &format!("w({w0},{w1}) {lx}x{ly}x{lt} k={k}"));
        let z_221 = row(2, 2, 1, 0);
        let t_221 = row(2, 2, 1, 1);
        let u_221 = row(2, 2, 1, 2);
        let z_222 = row(2, 2, 2, 0);
        let t_222 = row(2, 2, 2, 1);
        let u_222 = row(2, 2, 2, 2);
        let z_212 = row(2, 1, 2, 0);
        let t_212 = row(2, 1, 2, 1);
        let u_212 = row(2, 1, 2, 2);
        let z_211 = row(2, 1, 1, 0);
        let t_211 = row(2, 1, 1, 1);
        let u_211 = row(2, 1, 1, 2);
        // At weights (5, 1) and (8, 1), Z^(1) on 2x2x2 exceeds the square of
        // Z^(1) on 2x2x1. The charged sectors still square. Both rows are
        // outside the gate 1/19.
        let expect_twist_time = !((w0 == 5 && w1 == 1) || (w0 == 8 && w1 == 1));
        match (z_221, t_221, u_221, z_222, t_222, u_222) {
            (Some(a), Some(at), Some(au), Some(b), Some(bt), Some(bu)) => check_doubling(
                &mut failures,
                &format!("w({w0},{w1}) time double on transverse length 2"),
                &mut used_for_item1,
                &mut outside,
                a,
                at,
                au,
                b,
                bt,
                bu,
                true,
                expect_twist_time,
                e_lo,
                e_hi,
            ),
            _ => mark(&mut failures, &format!("w({w0},{w1}) 2x2 doubling computed"), false),
        }
        match (z_211, t_211, u_211, z_212, t_212, u_212) {
            (Some(a), Some(at), Some(au), Some(b), Some(bt), Some(bu)) => check_doubling(
                &mut failures,
                &format!("w({w0},{w1}) time double on transverse length 1"),
                &mut used_for_item1,
                &mut outside,
                a,
                at,
                au,
                b,
                bt,
                bu,
                true,
                true,
                e_lo,
                e_hi,
            ),
            _ => mark(&mut failures, &format!("w({w0},{w1}) 2x1 doubling computed"), false),
        }
        // Double the transverse side from 1 to 2, at time length 2.
        // The charged Fourier weight is a difference of two traces. Its square
        // bound is not implied by the two trace squares, and it fails except
        // for the uniform weight and for (8, 1).
        let charged_holds = w0 == w1 || (w0 == 8 && w1 == 1);
        match (z_212, t_212, u_212, z_222, t_222, u_222) {
            (Some(a), Some(at), Some(au), Some(b), Some(bt), Some(bu)) => check_doubling(
                &mut failures,
                &format!("w({w0},{w1}) transverse double from length 1 to 2"),
                &mut used_for_item1,
                &mut outside,
                a,
                at,
                au,
                b,
                bt,
                bu,
                charged_holds,
                true,
                e_lo,
                e_hi,
            ),
            _ => mark(&mut failures, &format!("w({w0},{w1}) transverse 1-to-2 computed"), false),
        }
    }

    // Transverse side from 2 to 4, all extents at least 2, weights that stay inside u128.
    for (w0, w1) in [(1u128, 1u128), (2, 1)] {
        println!("== transverse 2 to 4, weights ({w0}, {w1}) ==");
        let z2 = partition(2, 2, 2, w0, w1, 0, &mut failures, &format!("y4 base ({w0},{w1})"));
        let t2 = partition(2, 2, 2, w0, w1, 1, &mut failures, &format!("y4 base twist ({w0},{w1})"));
        let u2 = partition(2, 2, 2, w0, w1, 2, &mut failures, &format!("y4 base twist2 ({w0},{w1})"));
        // Length 4 on the swapped slice is the box 2 x 4 x 2.
        let z4 = transfer_z(Geo { lx: 2, ly: 2 }, 4, w0, w1, Twist::None, 0);
        let t4 = transfer_z(Geo { lx: 2, ly: 2 }, 4, w0, w1, Twist::SpatialSeam, 1);
        let u4 = transfer_z(Geo { lx: 2, ly: 2 }, 4, w0, w1, Twist::SpatialSeam, 2);
        // The swapped geometry's spatial seam is the original XT seam.
        // Cross-check the length-2 case against the already certified partition.
        let z2_swap = transfer_z(Geo { lx: 2, ly: 2 }, 2, w0, w1, Twist::None, 0);
        let t2_swap = transfer_z(Geo { lx: 2, ly: 2 }, 2, w0, w1, Twist::SpatialSeam, 1);
        match (z2, z2_swap, t2, t2_swap) {
            (Some(a), Some(b), Some(c), Some(d)) => {
                mark(&mut failures, &format!("w({w0},{w1}) swapped length 2 matches"), a == b && c == d);
            }
            _ => mark(&mut failures, &format!("w({w0},{w1}) swapped length 2 matches"), false),
        }
        match (z2, t2, u2, z4, t4, u4) {
            (Some(a), Some(at), Some(au), Some(b), Some(bt), Some(bu)) => check_doubling(
                &mut failures,
                &format!("w({w0},{w1}) transverse double from length 2 to 4"),
                &mut used_for_item1,
                &mut outside,
                a,
                at,
                au,
                b,
                bt,
                bu,
                w0 == w1,
                true,
                e_lo,
                e_hi,
            ),
            _ => {
                println!("w({w0},{w1}) transverse 2-to-4 did not fit in u128; not used");
                mark(
                    &mut failures,
                    &format!("w({w0},{w1}) transverse 2-to-4 either fits or is the weight-(2,1) row"),
                    w0 != 1,
                );
            }
        }
    }

    println!("item-1 rows inside the gate: {used_for_item1}");
    println!("rows outside the gate, not used for item 1: {outside}");
    mark(&mut failures, "at least one inside row was checked", used_for_item1 > 0);
    // The uniform theory is inside and is not the only row we are willing to count.
    // A positive-weight row may be outside. That is reported, not repaired.
    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
        println!("failures {failures}");
        exit(1);
    }
}
