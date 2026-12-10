// Exact checks for the Z_N tube bound.
// Standard library only. Certificates are integer comparisons.
// A floating reading of a logarithm is not used.

use std::process::exit;

fn mark(failures: &mut u32, name: &str, ok: bool) {
    println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
    if !ok {
        *failures += 1;
    }
}

fn pow_u128(base: u128, exp: u32) -> Option<u128> {
    let mut out = 1u128;
    for _ in 0..exp {
        out = out.checked_mul(base)?;
    }
    Some(out)
}

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn digit(code: usize, place: usize) -> u32 {
    let mut c = code;
    for _ in 0..place {
        c /= 3;
    }
    (c % 3) as u32
}

fn flux(code: usize, lx: usize) -> u32 {
    let mut s = 0u32;
    for x in 0..lx {
        s += digit(code, x);
    }
    s % 3
}

struct Grid {
    total: u128,
    row_poly: [u128; 3],
    twist: [u128; 3],
}

fn enumerate_z3(lx: u32, ly: u32, w0: u128, w1: u128) -> Option<Grid> {
    let n = (lx * ly) as usize;
    let n_links = 2 * n;
    let mut states: u64 = 1;
    for _ in 0..n_links {
        states = states.checked_mul(3)?;
    }
    let weights = [w0, w1, w1];
    let mut row_poly = [0u128; 3];
    let mut twist = [0u128; 3];
    let lx_us = lx as usize;
    let ly_us = ly as usize;
    for code in 0..states {
        let mut c = code;
        let mut horiz = [0u32; 16];
        let mut vert = [0u32; 16];
        for i in 0..n {
            horiz[i] = (c % 3) as u32;
            c /= 3;
        }
        for i in 0..n {
            vert[i] = (c % 3) as u32;
            c /= 3;
        }
        let mut rest = 1u128;
        let mut corner = 0u32;
        for y in 0..ly_us {
            for x in 0..lx_us {
                let here = x + lx_us * y;
                let right = (x + 1) % lx_us + lx_us * y;
                let up = x + lx_us * ((y + 1) % ly_us);
                let mut h = horiz[here] + vert[right];
                h = (h + 3 - horiz[up]) % 3;
                h = (h + 3 - vert[here]) % 3;
                // One plaquette, at (0, 0), carries the center twist.
                // Shifting a whole column is a power of that twist and is
                // trivial when the column length is a multiple of 3.
                if x == 0 && y == 0 {
                    corner = h;
                } else {
                    rest = rest.checked_mul(weights[h as usize])?;
                }
            }
        }
        let mut poly = 0u32;
        for x in 0..lx_us {
            poly = (poly + horiz[x]) % 3;
        }
        for k in 0..3u32 {
            let shifted = (corner + 3 - k) % 3;
            let weight = rest.checked_mul(weights[shifted as usize])?;
            twist[k as usize] = twist[k as usize].checked_add(weight)?;
            if k == 0 {
                row_poly[poly as usize] = row_poly[poly as usize].checked_add(weight)?;
            }
        }
    }
    Some(Grid {
        total: twist[0],
        row_poly,
        twist,
    })
}

fn build_transfer(lx: usize, w0: u128, w1: u128, twist_k: u32) -> Option<Vec<u128>> {
    let dim = 3usize.pow(lx as u32);
    let weights = [w0, w1, w1];
    let mut t = vec![0u128; dim * dim];
    for s in 0..dim {
        for sp in 0..dim {
            let mut sum = 0u128;
            for v in 0..dim {
                let mut prod = 1u128;
                for x in 0..lx {
                    let sx = digit(s, x);
                    let spx = digit(sp, x);
                    let vx = digit(v, x);
                    let vx1 = digit(v, (x + 1) % lx);
                    let h = (sx + vx1 + 6 - spx - vx) % 3;
                    // The twisted step modifies only the plaquette at x = 0
                    // of this time layer. One such step, not one per layer.
                    let used = if twist_k != 0 && x == 0 {
                        (h + 3 - twist_k) % 3
                    } else {
                        h
                    };
                    prod = prod.checked_mul(weights[used as usize])?;
                }
                sum = sum.checked_add(prod)?;
            }
            t[sp * dim + s] = sum;
        }
    }
    Some(t)
}

fn mul_mat(a: &[u128], b: &[u128], dim: usize) -> Option<Vec<u128>> {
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

fn matrix_power_sectors(lx: usize, ly: u32, w0: u128, w1: u128) -> Option<(u128, [u128; 3])> {
    let dim = 3usize.pow(lx as u32);
    let t = build_transfer(lx, w0, w1, 0)?;
    let mut acc = vec![0u128; dim * dim];
    for i in 0..dim {
        acc[i * dim + i] = 1;
    }
    for _ in 0..ly {
        acc = mul_mat(&acc, &t, dim)?;
    }
    let mut total = 0u128;
    let mut sectors = [0u128; 3];
    for s in 0..dim {
        let d = acc[s * dim + s];
        total = total.checked_add(d)?;
        let e = flux(s, lx) as usize;
        sectors[e] = sectors[e].checked_add(d)?;
    }
    Some((total, sectors))
}

// Trace of one twisted time step followed by ly-1 untwisted steps.
fn twisted_trace(lx: usize, ly: u32, w0: u128, w1: u128, twist_k: u32) -> Option<u128> {
    let dim = 3usize.pow(lx as u32);
    let plain = build_transfer(lx, w0, w1, 0)?;
    let twisted = build_transfer(lx, w0, w1, twist_k)?;
    let mut acc = vec![0u128; dim * dim];
    for i in 0..dim {
        acc[i * dim + i] = 1;
    }
    for _ in 0..ly.saturating_sub(1) {
        acc = mul_mat(&acc, &plain, dim)?;
    }
    let full = mul_mat(&twisted, &acc, dim)?;
    let mut total = 0u128;
    for s in 0..dim {
        total = total.checked_add(full[s * dim + s])?;
    }
    Some(total)
}

fn family_rectangle(
    failures: &mut u32,
    label: &str,
    gamma: &[u128],
    n: u32,
) -> Option<()> {
    let area = 2 * n * n;
    let area2 = 4 * n * n;
    let mut a_small = Vec::new();
    let mut a_large = Vec::new();
    for &g in gamma {
        a_small.push(pow_u128(g, area)?);
        a_large.push(pow_u128(g, area2)?);
    }
    let z_small: u128 = a_small.iter().try_fold(0u128, |s, v| s.checked_add(*v))?;
    let z_large: u128 = a_large.iter().try_fold(0u128, |s, v| s.checked_add(*v))?;
    let a0 = a_small[0];
    let b0 = a_large[0];
    let bound = a0.checked_mul(z_small)?;
    let within = z_large <= bound;
    mark(
        failures,
        &format!("{label} S <= y at n={n} (Z_large <= A_0 Z_small)"),
        within,
    );
    println!(
        "{label} n={n} areas {area},{area2} A_small={a_small:?} Z_small={z_small} Z_large={z_large} A0*Z_small={bound}"
    );
    // Cancel gcd(b_0, A_0^2) before multiplying, so the n=3 powers stay in u128.
    let a0_sq = a0.checked_mul(a0)?;
    let g = gcd_u128(b0, a0_sq);
    let vacuum_left = (b0 / g).checked_mul(z_small)?.checked_mul(z_small)?;
    let vacuum_right = (a0_sq / g).checked_mul(z_large)?;
    mark(
        failures,
        &format!("{label} vacuum cost <= kappa at n={n}"),
        vacuum_left >= vacuum_right,
    );
    println!(
        "{label} vacuum reduced {vacuum_left} >= {vacuum_right} (divisor {g})"
    );
    let mut squares = true;
    for e in 0..gamma.len() {
        let sq = a_small[e].checked_mul(a_small[e])?;
        if a_large[e] != sq {
            squares = false;
        }
    }
    mark(
        failures,
        &format!("{label} each sector doubles exactly at n={n}"),
        squares,
    );
    Some(())
}

fn main() {
    let mut failures = 0u32;
    println!("geometry: rectangle (n, 2n), area 2 n^2; short side doubled to (2n, 2n), area 4 n^2");
    println!("y = exp(kappa) - 1. The comparison S <= y is Z_large <= A_0 * Z_small.");
    println!("vacuum cost <= kappa is b_0 * Z_small^2 >= A_0^2 * Z_large.");

    let left_ninth = 2u128 * 9 * 50 * 361 + 29 * 19 * 9;
    let right_ninth = 19u128 * 50 * 361;
    mark(
        &mut failures,
        "2/19 + 29/(50*361) < 1/9",
        left_ninth < right_ninth,
    );
    println!("ninth cleared: {left_ninth} < {right_ninth}");

    let left_loss = 29u128 * 12 * 60;
    let right_loss = 288u128 * 95;
    mark(
        &mut failures,
        "(29/288)*(12/95) < 1/60",
        left_loss < right_loss,
    );
    println!("loss cleared: {left_loss} < {right_loss}");

    mark(
        &mut failures,
        "(17/20) - (5/6) = 1/60",
        17u128 * 6 - 5 * 20 == 2 && 2 * 60 == 120,
    );
    mark(
        &mut failures,
        "(17/60)*(12/5) = 17/25",
        12u128 * 25 == 60 * 5,
    );
    mark(
        &mut failures,
        "3*(17/60) = 17/20",
        3u128 * 20 == 60,
    );
    mark(
        &mut failures,
        "(12/5)*(1/19) = 12/95",
        5u128 * 19 == 95,
    );
    mark(
        &mut failures,
        "2*(18/19)^2 > (1/19)^2",
        2u128 * 18 * 18 > 1,
    );
    mark(&mut failures, "19 < 20", 19u128 < 20);
    mark(
        &mut failures,
        "2 - 17/475 = 933/475",
        2u128 * 475 - 17 == 933,
    );

    println!("-- counter-model N=4, gamma = (1, 1, 2, 1), no twist positivity --");
    let g = [1u128, 1, 2, 1];
    let area = 8u32;
    let area2 = 16u32;
    let mut a_small = [0u128; 4];
    let mut a_large = [0u128; 4];
    for e in 0..4 {
        a_small[e] = pow_u128(g[e], area).unwrap_or(0);
        a_large[e] = pow_u128(g[e], area2).unwrap_or(0);
    }
    let z24: u128 = a_small.iter().sum();
    let z44: u128 = a_large.iter().sum();
    mark(&mut failures, "counter-model powers did not overflow", a_small[2] == 256 && a_large[2] == 65536);
    mark(&mut failures, "Z(2,4) = 259", z24 == 259);
    mark(&mut failures, "Z(4,4) = 65539", z44 == 65539);
    let twenty = 20u128.checked_mul(z24).and_then(|v| v.checked_mul(z24));
    let twenty_one = 21u128.checked_mul(z44);
    let ratio_ok = match (twenty, twenty_one) {
        (Some(a), Some(b)) => a < b,
        _ => false,
    };
    mark(
        &mut failures,
        "20 Z(2,4)^2 < 21 Z(4,4)",
        ratio_ok,
    );
    println!("counter-model 20*Z(2,4)^2={twenty:?} 21*Z(4,4)={twenty_one:?}");
    mark(&mut failures, "A_1 = A_3 on the counter-model", a_small[1] == a_small[3]);
    let twist1 = a_small[0] as i128 - a_small[2] as i128;
    mark(&mut failures, "Z^(1)(2,4) = A_0 - A_2 < 0", twist1 < 0);
    mark(&mut failures, "rho_2(2,4) = 256 > 1", a_small[2] / a_small[0] == 256);
    let mut pure = true;
    for e in 0..4 {
        if a_large[e] != a_small[e] * a_small[e] {
            pure = false;
        }
    }
    mark(&mut failures, "counter-model sector costs vanish", pure);
    println!(
        "counter-model A(2,4)={a_small:?} Z(2,4)={z24} Z(4,4)={z44} rho_2={} Z^(1)={twist1}",
        a_small[2] / a_small[0]
    );

    println!("-- positive family N=3, lambda = (5, 2, 2) --");
    for n in [1u32, 2, 3] {
        if family_rectangle(&mut failures, "N3", &[5, 2, 2], n).is_none() {
            mark(&mut failures, &format!("N3 arithmetic at n={n}"), false);
        }
        let area = 2 * n * n;
        let a0 = pow_u128(5, area).unwrap_or(0);
        let a1 = pow_u128(2, area).unwrap_or(0);
        mark(
            &mut failures,
            &format!("N3 twist Z^(1) = A_0 - A_1 > 0 at area {area}"),
            a0 > a1,
        );
    }

    println!("-- positive family N=4, gamma = (6, 3, 2, 3), not used to choose the constant --");
    for n in [1u32, 2] {
        if family_rectangle(&mut failures, "N4pos", &[6, 3, 2, 3], n).is_none() {
            mark(&mut failures, &format!("N4pos arithmetic at n={n}"), false);
        }
        let area = 2 * n * n;
        let a0 = pow_u128(6, area).unwrap_or(0);
        let a1 = pow_u128(3, area).unwrap_or(0);
        let a2 = pow_u128(2, area).unwrap_or(0);
        let a3 = pow_u128(3, area).unwrap_or(0);
        mark(
            &mut failures,
            &format!("N4pos charge conjugation at area {area}"),
            a1 == a3,
        );
        let z1 = a0 as i128 - a2 as i128;
        let z2 = a0 as i128 - a1 as i128 + a2 as i128 - a3 as i128;
        mark(
            &mut failures,
            &format!("N4pos twists positive at area {area}"),
            z1 > 0 && z2 > 0,
        );
        println!("N4pos area {area} Z^(1)={z1} Z^(2)={z2}");
    }

    println!("-- anchor 1x1, hand count: one plaquette is identically 0 --");
    match enumerate_z3(1, 1, 5, 2) {
        Some(g) => {
            mark(&mut failures, "Z3 1x1 total = 45", g.total == 45);
            mark(
                &mut failures,
                "Z3 1x1 row poly = (15, 15, 15)",
                g.row_poly == [15, 15, 15],
            );
            mark(
                &mut failures,
                "Z3 1x1 twists = (45, 18, 18)",
                g.twist == [45, 18, 18],
            );
            println!(
                "Z3 1x1 total={} row={:?} twist={:?}",
                g.total, g.row_poly, g.twist
            );
        }
        None => mark(&mut failures, "Z3 1x1 enumeration", false),
    }

    println!("-- Z3 enumeration against the transfer matrix --");
    let shapes = [
        (1u32, 1u32),
        (2, 1),
        (1, 2),
        (2, 2),
        (3, 1),
        (1, 3),
        (3, 2),
        (2, 3),
        (4, 1),
        (1, 4),
        (4, 2),
        (2, 4),
    ];
    let mut grids: Vec<((u32, u32), Grid)> = Vec::new();
    for (lx, ly) in shapes {
        let enumerated = enumerate_z3(lx, ly, 5, 2);
        let transferred = matrix_power_sectors(lx as usize, ly, 5, 2);
        let twist1 = twisted_trace(lx as usize, ly, 5, 2, 1);
        let twist2 = twisted_trace(lx as usize, ly, 5, 2, 2);
        match (enumerated, transferred, twist1, twist2) {
            (Some(g), Some((tr, sectors)), Some(t1), Some(t2)) => {
                let cover = g.row_poly[0] + g.row_poly[1] + g.row_poly[2] == g.total;
                mark(
                    &mut failures,
                    &format!("Z3 {lx}x{ly} row sectors cover the total"),
                    cover && g.total > 0,
                );
                mark(
                    &mut failures,
                    &format!("Z3 {lx}x{ly} charge conjugation H1 = H2"),
                    g.row_poly[1] == g.row_poly[2],
                );
                mark(
                    &mut failures,
                    &format!("Z3 {lx}x{ly} twist 0 equals the total"),
                    g.twist[0] == g.total,
                );
                mark(
                    &mut failures,
                    &format!("Z3 {lx}x{ly} twisted weights are conjugate"),
                    g.twist[1] == g.twist[2],
                );
                mark(
                    &mut failures,
                    &format!("Z3 {lx}x{ly} transfer trace equals enumeration"),
                    tr == g.total && sectors == g.row_poly,
                );
                mark(
                    &mut failures,
                    &format!("Z3 {lx}x{ly} twisted transfer equals enumeration"),
                    t1 == g.twist[1] && t2 == g.twist[2],
                );
                let area = lx * ly;
                let expect0 = pow_u128(27, area).unwrap_or(0);
                let expect1 = pow_u128(9, area).unwrap_or(0);
                let divisible = g.twist[0] >= g.twist[1] && (g.twist[0] - g.twist[1]) % 3 == 0;
                let a0 = if divisible {
                    (g.twist[0] + 2 * g.twist[1]) / 3
                } else {
                    0
                };
                let a1 = if divisible {
                    (g.twist[0] - g.twist[1]) / 3
                } else {
                    0
                };
                mark(
                    &mut failures,
                    &format!("Z3 {lx}x{ly} Fourier sectors are nonnegative integers"),
                    divisible && a0 + 2 * a1 == g.total && a0 >= a1,
                );
                mark(
                    &mut failures,
                    &format!("Z3 {lx}x{ly} Fourier sectors equal (27, 9, 9)^area"),
                    a0 == expect0 && a1 == expect1,
                );
                let uniform = g.row_poly[0] == g.row_poly[1]
                    && g.row_poly[1] == g.row_poly[2]
                    && g.row_poly[0].checked_mul(3) == Some(g.total);
                mark(
                    &mut failures,
                    &format!("Z3 {lx}x{ly} row-0 Polyakov is uniform"),
                    uniform,
                );
                println!(
                    "Z3 {lx}x{ly} total={} row={:?} twist={:?} fourier=({}, {}, {}) expect=({}, {}, {})",
                    g.total, g.row_poly, g.twist, a0, a1, a1, expect0, expect1, expect1
                );
                grids.push(((lx, ly), g));
            }
            _ => {
                mark(
                    &mut failures,
                    &format!("Z3 {lx}x{ly} arithmetic stayed inside u128"),
                    false,
                );
            }
        }
    }

    println!("-- doubling pairs: trace square, then the rectangle bound when A_e <= A_0 --");
    let pairs = [
        ((1u32, 1u32), (2u32, 1u32), "x"),
        ((1, 2), (2, 2), "x"),
        ((2, 1), (4, 1), "x"),
        ((2, 2), (4, 2), "x"),
        ((1, 1), (1, 2), "y"),
        ((2, 1), (2, 2), "y"),
        ((1, 2), (1, 4), "y"),
        ((2, 2), (2, 4), "y"),
        ((3, 1), (3, 2), "y"),
        ((1, 3), (2, 3), "x"),
    ];
    for (small, large, dir) in pairs {
        let gs = grids.iter().find(|g| g.0 == small);
        let gl = grids.iter().find(|g| g.0 == large);
        match (gs, gl) {
            (Some((_, s)), Some((_, l))) => {
                let mut row_square = true;
                for e in 0..3 {
                    match s.row_poly[e].checked_mul(s.row_poly[e]) {
                        Some(sq) => {
                            if l.row_poly[e] > sq {
                                row_square = false;
                            }
                        }
                        None => row_square = false,
                    }
                }
                // The uniform row binning is not an invariant trace sector.
                // On these pairs the square bound fails, and that failure is the check.
                mark(
                    &mut failures,
                    &format!(
                        "Z3 row-poly is not a trace square {}x{} -> {}x{} along {dir}",
                        small.0, small.1, large.0, large.1
                    ),
                    !row_square,
                );
                let s_div = s.twist[0] >= s.twist[1] && (s.twist[0] - s.twist[1]) % 3 == 0;
                let l_div = l.twist[0] >= l.twist[1] && (l.twist[0] - l.twist[1]) % 3 == 0;
                if s_div && l_div {
                    let a0s = (s.twist[0] + 2 * s.twist[1]) / 3;
                    let a1s = (s.twist[0] - s.twist[1]) / 3;
                    let a0l = (l.twist[0] + 2 * l.twist[1]) / 3;
                    let a1l = (l.twist[0] - l.twist[1]) / 3;
                    let mut fourier_square = true;
                    for (b, a) in [(a0l, a0s), (a1l, a1s)] {
                        match a.checked_mul(a) {
                            Some(sq) => {
                                if b > sq {
                                    fourier_square = false;
                                }
                            }
                            None => fourier_square = false,
                        }
                    }
                    mark(
                        &mut failures,
                        &format!(
                            "Z3 Fourier trace square {}x{} -> {}x{} along {dir}",
                            small.0, small.1, large.0, large.1
                        ),
                        fourier_square,
                    );
                    let z_small = s.total;
                    let z_large = l.total;
                    let bound_ok = match a0s.checked_mul(z_small) {
                        Some(bound) => z_large <= bound && a1s <= a0s,
                        None => false,
                    };
                    mark(
                        &mut failures,
                        &format!(
                            "Z3 Fourier S <= y on {}x{} -> {}x{} along {dir}",
                            small.0, small.1, large.0, large.1
                        ),
                        bound_ok,
                    );
                    println!(
                        "pair {dir} {}x{} -> {}x{} A0 {} -> {} A1 {} -> {} Z {} -> {} row_square={row_square} fourier_square={fourier_square}",
                        small.0, small.1, large.0, large.1, a0s, a0l, a1s, a1l, z_small, z_large
                    );
                } else {
                    mark(
                        &mut failures,
                        &format!(
                            "Z3 Fourier sectors defined on {}x{} and {}x{}",
                            small.0, small.1, large.0, large.1
                        ),
                        false,
                    );
                }
            }
            _ => mark(
                &mut failures,
                &format!(
                    "Z3 pair {}x{} -> {}x{} was enumerated",
                    small.0, small.1, large.0, large.1
                ),
                false,
            ),
        }
    }

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({failures} failures)");
        exit(1);
    }
}
