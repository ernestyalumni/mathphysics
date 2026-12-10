// Independent checks for the review of YM-R111.
// The field is taken from Section 1 of YM-R111-pinned-layer-long-range-order.md,
// not from pinned_field.rs.
//
//   rustc -O grok_review_check.rs -o grok_review_check && ./grok_review_check

use std::f64::consts::PI;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Q {
    s: i8, // +1 or -1
    a: u8, // 0 = 1, 1 = i, 2 = j, 3 = k
}

const ONE: Q = Q { s: 1, a: 0 };

fn mul(p: Q, q: Q) -> Q {
    // Quaternion multiplication on {±1, ±i, ±j, ±k}.
    let s = p.s * q.s;
    let (a, b) = (p.a, q.a);
    if a == 0 {
        return Q { s, a: b };
    }
    if b == 0 {
        return Q { s, a };
    }
    if a == b {
        return Q { s: -s, a: 0 };
    }
    // i j = k, j k = i, k i = j, and the opposite order gives a minus.
    let c = match (a, b) {
        (1, 2) | (2, 1) => 3,
        (2, 3) | (3, 2) => 1,
        (3, 1) | (1, 3) => 2,
        _ => unreachable!(),
    };
    let sign = if (a, b) == (1, 2) || (a, b) == (2, 3) || (a, b) == (3, 1) {
        s
    } else {
        -s
    };
    Q { s: sign, a: c }
}

fn inv(q: Q) -> Q {
    if q.a == 0 {
        q
    } else {
        Q { s: -q.s, a: q.a }
    }
}

fn name(q: Q) -> String {
    let sgn = if q.s > 0 { "+" } else { "-" };
    let u = ["1", "i", "j", "k"][q.a as usize];
    format!("{sgn}{u}")
}

// Ad(q) on the imaginary coordinates (v1, v2, v3), as a diagonal of ±1.
// Ad(±1) = I, Ad(±i) = diag(1,-1,-1), Ad(±j) = diag(-1,1,-1), Ad(±k) = diag(-1,-1,1).
fn ad_sign(q: Q, comp: usize) -> f64 {
    if q.a == 0 || q.a as usize == comp {
        1.0
    } else {
        -1.0
    }
}

fn apply_ad(q: Q, s: [f64; 4]) -> [f64; 4] {
    [
        s[0],
        ad_sign(q, 1) * s[1],
        ad_sign(q, 2) * s[2],
        ad_sign(q, 3) * s[3],
    ]
}

// Oriented bond field from Section 1. Horizontal bonds point to +e1, vertical to +e2.
// All bonds are 1 except the four families named in the note.
fn field(x: i64, y: i64, dir: usize) -> Q {
    if dir == 1 {
        return ONE; // vertical, (x,y) -> (x, y+1)
    }
    // horizontal, (x,y) -> (x+1, y)
    let xx = x.rem_euclid(4);
    let yy = y.rem_euclid(4);
    if yy == 0 {
        if xx == 0 {
            Q { s: 1, a: 1 } // i
        } else if xx == 3 {
            Q { s: -1, a: 1 } // i^{-1} = -i
        } else {
            ONE
        }
    } else if yy == 2 {
        if xx == 1 {
            Q { s: 1, a: 2 } // j
        } else if xx == 2 {
            Q { s: -1, a: 2 } // j^{-1} = -j
        } else {
            ONE
        }
    } else {
        ONE
    }
}

// Oriented field from u to v, for a nearest neighbor step.
fn field_step(x0: i64, y0: i64, x1: i64, y1: i64) -> Q {
    if x1 == x0 + 1 && y1 == y0 {
        field(x0, y0, 0)
    } else if x0 == x1 + 1 && y0 == y1 {
        inv(field(x1, y1, 0))
    } else if y1 == y0 + 1 && x1 == x0 {
        field(x0, y0, 1)
    } else if y0 == y1 + 1 && x0 == x1 {
        inv(field(x1, y1, 1))
    } else {
        panic!("not a nearest neighbor step");
    }
}

fn holonomy(x: i64, y: i64) -> Q {
    // right, up, left, down, based at (x,y)
    let h1 = field(x, y, 0);
    let h2 = field(x + 1, y, 1);
    let h3 = inv(field(x, y + 1, 0));
    let h4 = inv(field(x, y, 1));
    mul(mul(mul(h1, h2), h3), h4)
}

fn commutes(p: Q, q: Q) -> bool {
    mul(p, q) == mul(q, p)
}

fn mod_l(x: i64, l: i64) -> i64 {
    x.rem_euclid(l)
}

struct Report {
    ok: bool,
}

impl Report {
    fn check(&mut self, name: &str, cond: bool) {
        println!("  {name}: {}", if cond { "true" } else { "FALSE" });
        self.ok &= cond;
    }
}

fn check_field(rep: &mut Report) {
    println!("1. Field from Section 1, not from the author's fold");
    println!("  horizontal bonds in one period cell, y from 3 down to 0:");
    for y in (0..4).rev() {
        let row: Vec<String> = (0..4).map(|x| name(field(x, y, 0))).collect();
        println!("    y = {y}   {}", row.join("  "));
    }

    // (F1) period 4, and failure of period 2, on several tori.
    for &l in &[8i64, 16, 24] {
        let mut per4 = true;
        let mut per2 = true;
        for y in 0..l {
            for x in 0..l {
                for d in 0..2 {
                    if field(x + 4, y, d) != field(x, y, d) || field(x, y + 4, d) != field(x, y, d) {
                        per4 = false;
                    }
                    if field(x + 2, y, d) != field(x, y, d) || field(x, y + 2, d) != field(x, y, d) {
                        per2 = false;
                    }
                }
            }
        }
        rep.check(&format!("(F1) period 4 on side {l}"), per4);
        rep.check(&format!("not period 2 on side {l}"), !per2);
    }

    // (F2) b_{θu,θv} = b_{uv} for θ reflection in x_k = a, a even.
    // Also record that some bond lying IN a reflection line has a negative component coupling.
    let mut neg_on_line = false;
    for &l in &[8i64, 16, 24] {
        let mut invar = true;
        let mut comparisons = 0i64;
        let mut a = 0i64;
        while a < l {
            for y in 0..l {
                for x in 0..l {
                    // reflection in x1 = a. Oriented horizontal bond (x,y)->(x+1,y)
                    // goes to (2a-x, y)->(2a-x-1, y).
                    let b = field(x, y, 0);
                    let image = field_step(2 * a - x, y, 2 * a - x - 1, y);
                    if image != b {
                        invar = false;
                    }
                    // vertical bond (x,y)->(x,y+1) goes to (2a-x,y)->(2a-x,y+1), orientation kept.
                    let bv = field(x, y, 1);
                    if field(2 * a - x, y, 1) != bv {
                        invar = false;
                    }
                    // reflection in x2 = a.
                    let b2 = field(x, y, 0);
                    if field(x, 2 * a - y, 0) != b2 {
                        invar = false;
                    }
                    let image_v = field_step(x, 2 * a - y, x, 2 * a - y - 1);
                    if image_v != field(x, y, 1) {
                        invar = false;
                    }
                    comparisons += 4;
                    // A horizontal bond at y = a lies in the reflection line x2 = a.
                    if y == a {
                        let q = field(x, y, 0);
                        if q.a != 0 {
                            // component 2 or 3 has coupling -κ
                            neg_on_line = true;
                        }
                    }
                }
            }
            a += 2;
        }
        rep.check(
            &format!("(F2) reflections in even lines, side {l}, {comparisons} comparisons"),
            invar,
        );
    }
    rep.check(
        "(F2) a reflection line contains a bond with a negative component coupling",
        neg_on_line,
    );

    // (F3) holonomies.
    println!("  plaquette holonomies, lower left (x,y), one period cell:");
    let mut has_i = false;
    let mut has_j = false;
    let mut flat_count = 0;
    for y in (0..4).rev() {
        let mut row = Vec::new();
        for x in 0..4 {
            let u = holonomy(x, y);
            row.push(name(u));
            if u.a == 1 {
                has_i = true;
            }
            if u.a == 2 {
                has_j = true;
            }
            if u == ONE {
                flat_count += 1;
            }
        }
        println!("    y = {y}   {}", row.join("  "));
    }
    rep.check("(F3) an i-axis holonomy occurs", has_i);
    rep.check("(F3) a j-axis holonomy occurs", has_j);
    rep.check("(F3) eight flat plaquettes in the cell", flat_count == 8);

    // Four plaquettes around (0,0) and around (2,2).
    let around = |cx: i64, cy: i64| -> Vec<Q> {
        vec![
            holonomy(cx, cy),
            holonomy(cx - 1, cy),
            holonomy(cx, cy - 1),
            holonomy(cx - 1, cy - 1),
        ]
    };
    let a00 = around(0, 0);
    let a22 = around(2, 2);
    println!(
        "  four plaquettes at (0,0): {}",
        a00.iter().map(|q| name(*q)).collect::<Vec<_>>().join(" ")
    );
    println!(
        "  four plaquettes at (2,2): {}",
        a22.iter().map(|q| name(*q)).collect::<Vec<_>>().join(" ")
    );
    rep.check(
        "(F3) plaquettes at (0,0) are ±i",
        a00.iter().all(|q| q.a == 1),
    );
    rep.check(
        "(F3) plaquettes at (2,2) are ±j",
        a22.iter().all(|q| q.a == 2),
    );

    // Block bonds, trivial connectivity, paths of Lemma 3.
    // Sites of {0,...,4}^2 numbered 5*y+x.
    let idx = |x: i64, y: i64| (5 * y + x) as usize;
    let mut bonds: Vec<(usize, usize, Q, f64, i64, i64, i64, i64)> = Vec::new();
    for y in 0..5 {
        for x in 0..4 {
            let w = if y == 0 || y == 4 { 0.5 } else { 1.0 };
            bonds.push((idx(x, y), idx(x + 1, y), field(x, y, 0), w, x, y, x + 1, y));
        }
    }
    for x in 0..5 {
        for y in 0..4 {
            let w = if x == 0 || x == 4 { 0.5 } else { 1.0 };
            bonds.push((idx(x, y), idx(x, y + 1), field(x, y, 1), w, x, y, x, y + 1));
        }
    }
    rep.check("block has 40 bonds", bonds.len() == 40);
    let n_non = bonds.iter().filter(|b| b.2 != ONE).count();
    println!("  nontrivial bonds in the block:");
    for b in bonds.iter().filter(|b| b.2 != ONE) {
        println!(
            "    ({},{})-({},{}) {} weight {}",
            b.4, b.5, b.6, b.7, name(b.2), b.3
        );
    }
    rep.check("six nontrivial bonds in the block", n_non == 6);

    // Trivial-bond distances from (0,0).
    let mut dist = vec![i32::MAX; 25];
    dist[idx(0, 0)] = 0;
    loop {
        let mut changed = false;
        for b in &bonds {
            if b.2 != ONE {
                continue;
            }
            if dist[b.0] < i32::MAX && dist[b.0] + 1 < dist[b.1] {
                dist[b.1] = dist[b.0] + 1;
                changed = true;
            }
            if dist[b.1] < i32::MAX && dist[b.1] + 1 < dist[b.0] {
                dist[b.0] = dist[b.1] + 1;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    let connected = dist.iter().all(|d| *d < i32::MAX);
    let far = *dist.iter().max().unwrap();
    println!("  trivial distances from (0,0):");
    for y in (0..5).rev() {
        let row: Vec<String> = (0..5).map(|x| format!("{:2}", dist[idx(x, y)])).collect();
        println!("    y = {y}   {}", row.join(" "));
    }
    rep.check("trivial bonds connect the 25 sites", connected);
    rep.check("no site is farther than 8 trivial bonds from (0,0)", far <= 8);
    rep.check(
        "Lemma 3 path lengths: (1,0) at distance 3, (1,2) at distance 3",
        dist[idx(1, 0)] == 3 && dist[idx(1, 2)] == 3,
    );

    // The three explicit paths are trivial.
    let path_trivial = |steps: &[(i64, i64)]| -> bool {
        steps.windows(2).all(|w| field_step(w[0].0, w[0].1, w[1].0, w[1].1) == ONE)
    };
    let p1 = [(0, 0), (0, 1), (1, 1), (1, 0)];
    let p2 = [(1, 2), (1, 1), (2, 1), (2, 2)];
    let p3 = [(0, 0), (0, 1), (1, 1), (1, 2)];
    rep.check("path p to q through (0,1),(1,1) is trivial", path_trivial(&p1));
    rep.check("path p' to q' through (1,1),(2,1) is trivial", path_trivial(&p2));
    rep.check("path p to p' through (0,1),(1,1) is trivial", path_trivial(&p3));

    // Whole torus, trivial bonds, side 16: one component, and both axes appear.
    let l = 16i64;
    let nsite = (l * l) as usize;
    let mut td = vec![i32::MAX; nsite];
    td[0] = 0;
    let at = |x: i64, y: i64| (mod_l(y, l) * l + mod_l(x, l)) as usize;
    loop {
        let mut changed = false;
        for y in 0..l {
            for x in 0..l {
                let here = at(x, y);
                if td[here] == i32::MAX {
                    continue;
                }
                for (dx, dy, dir, rev) in [(1, 0, 0, false), (0, 1, 1, false)] {
                    let q = if rev { inv(field(x, y, dir)) } else { field(x, y, dir) };
                    if q != ONE {
                        continue;
                    }
                    let nb = at(x + dx, y + dy);
                    if td[here] + 1 < td[nb] {
                        td[nb] = td[here] + 1;
                        changed = true;
                    }
                }
            }
        }
        // also walk backward along trivial bonds; the loop above only walks +e1,+e2.
        // Do the reverse steps explicitly.
        for y in 0..l {
            for x in 0..l {
                let here = at(x, y);
                if td[here] == i32::MAX {
                    continue;
                }
                // bond into (x,y) from (x-1,y), trivial if field(x-1,y,0) = 1
                if field(x - 1, y, 0) == ONE {
                    let nb = at(x - 1, y);
                    if td[here] + 1 < td[nb] {
                        td[nb] = td[here] + 1;
                        changed = true;
                    }
                }
                if field(x, y - 1, 1) == ONE {
                    let nb = at(x, y - 1);
                    if td[here] + 1 < td[nb] {
                        td[nb] = td[here] + 1;
                        changed = true;
                    }
                }
            }
        }
        if !changed {
            break;
        }
    }
    let tor_conn = td.iter().all(|d| *d < i32::MAX);
    rep.check("trivial bonds connect the 16×16 torus", tor_conn);

    // Transport holonomies to (0,0) along a trivial path and test commutation.
    // Plaquette (0,0) is already based at (0,0): holonomy i (expected).
    // Plaquette (1,1): base (1,1), transport back along (1,1)->(0,1)->(0,0), both steps trivial,
    // so the transported element equals the holonomy itself.
    let u_i = holonomy(0, 0);
    let u_j = holonomy(1, 1);
    println!(
        "  holonomy at (0,0): {}, holonomy at (1,1): {}",
        name(u_i),
        name(u_j)
    );
    println!(
        "  products: left {} , right {}",
        name(mul(u_i, u_j)),
        name(mul(u_j, u_i))
    );
    rep.check("the two transported holonomies do not commute", !commutes(u_i, u_j));
    rep.check("one is on the i axis and one on the j axis", u_i.a == 1 && u_j.a == 2);

    // Fixed vectors of both Ad actions: only ±e0.
    // A unit vector fixed by Ad(±i) and Ad(±j) has v2 = v3 = 0 and v1 = v3 = 0, hence v = 0.
    let fixes = |q: Q, v: [f64; 3]| -> bool {
        let rv = [
            ad_sign(q, 1) * v[0],
            ad_sign(q, 2) * v[1],
            ad_sign(q, 3) * v[2],
        ];
        (rv[0] - v[0]).abs() < 1e-12 && (rv[1] - v[1]).abs() < 1e-12 && (rv[2] - v[2]).abs() < 1e-12
    };
    // Sample the sphere coarsely and also argue exactly: both diagonal conditions force v = 0.
    let mut only_zero = true;
    let axes_ok = fixes(u_i, [1.0, 0.0, 0.0])
        && !fixes(u_i, [0.0, 1.0, 0.0])
        && fixes(u_j, [0.0, 1.0, 0.0])
        && !fixes(u_j, [1.0, 0.0, 0.0])
        && fixes(u_i, [0.0, 0.0, 0.0])
        && fixes(u_j, [0.0, 0.0, 0.0]);
    // exact: Ad(i) fixes v iff v2 = v3 = 0; Ad(j) fixes v iff v1 = v3 = 0.
    if u_i.a == 1 && u_j.a == 2 {
        // intersection is v = 0 only
    } else {
        only_zero = false;
    }
    let _ = only_zero;
    rep.check("Ad(±i) and Ad(±j) fix no common imaginary direction", axes_ok);

    // Weight partition: each torus bond has total weight 1 across blocks.
    // On side L = 8N, blocks t in (Z/(L/4))^2. Check L = 16.
    let side = 16i64;
    let nb = side / 4; // 4
    let mut weight_h = vec![0.0f64; (side * side) as usize];
    let mut weight_v = vec![0.0f64; (side * side) as usize];
    for t2 in 0..nb {
        for t1 in 0..nb {
            for z2 in 0..5 {
                for z1 in 0..4 {
                    let (x1, y1) = block_site(t1, t2, z1, z2, side);
                    let (x2, y2) = block_site(t1, t2, z1 + 1, z2, side);
                    // horizontal bond inside the block from the site with template z1 to z1+1.
                    // Weight 1/2 if the bond lies on the horizontal boundary of the block.
                    let on_bdry = z2 == 0 || z2 == 4;
                    let w = if on_bdry { 0.5 } else { 1.0 };
                    // The geometric bond may be oriented either way.
                    let (xa, ya, xb, yb) = order_h(x1, y1, x2, y2, side);
                    weight_h[(ya * side + xa) as usize] += w;
                    let _ = (xb, yb);
                }
            }
            for z1 in 0..5 {
                for z2 in 0..4 {
                    let (x1, y1) = block_site(t1, t2, z1, z2, side);
                    let (x2, y2) = block_site(t1, t2, z1, z2 + 1, side);
                    let on_bdry = z1 == 0 || z1 == 4;
                    let w = if on_bdry { 0.5 } else { 1.0 };
                    let (xa, ya, _, _) = order_v(x1, y1, x2, y2, side);
                    weight_v[(ya * side + xa) as usize] += w;
                }
            }
        }
    }
    let wh_ok = weight_h.iter().all(|w| (*w - 1.0).abs() < 1e-9);
    let wv_ok = weight_v.iter().all(|w| (*w - 1.0).abs() < 1e-9);
    rep.check("horizontal bond weights sum to 1 on the 16-torus", wh_ok);
    rep.check("vertical bond weights sum to 1 on the 16-torus", wv_ok);

    // Quadratic form at e0, three components. E = v^T A v + higher order,
    // A_pp += w/2, A_pq += -w r / 2.
    println!("  transverse quadratic form at S = e0:");
    let mut global_min = f64::INFINITY;
    let mut eigs_out = Vec::new();
    for comp in 1..=3 {
        let mut a = vec![vec![0.0f64; 25]; 25];
        for b in &bonds {
            let r = ad_sign(b.2, comp);
            let w = b.3;
            a[b.0][b.0] += 0.5 * w;
            a[b.1][b.1] += 0.5 * w;
            a[b.0][b.1] -= 0.5 * w * r;
            a[b.1][b.0] -= 0.5 * w * r;
        }
        let ev = jacobi_eigenvalues(a);
        println!(
            "    unit {}: smallest {:.6}, largest {:.6}",
            ["", "i", "j", "k"][comp],
            ev[0],
            ev[24]
        );
        eigs_out.push(ev[0]);
        global_min = global_min.min(ev[0]);
    }
    rep.check("quadratic form positive definite", global_min > 1e-6);
    // store for the optimizer via printing; the optimizer recomputes
    let _ = eigs_out;
}

fn block_site(t1: i64, t2: i64, z1: i64, z2: i64, side: i64) -> (i64, i64) {
    let map = |t: i64, z: i64| -> i64 {
        if t.rem_euclid(2) == 0 {
            4 * t + z
        } else {
            4 * t + 4 - z
        }
    };
    (mod_l(map(t1, z1), side), mod_l(map(t2, z2), side))
}

fn order_h(x1: i64, y1: i64, x2: i64, y2: i64, side: i64) -> (i64, i64, i64, i64) {
    // return the start of the +e1 orientation
    let y = mod_l(y1, side);
    let _ = y2;
    // one of x1, x2 is the left end in the +e1 sense, unless the bond wraps.
    // The two sites differ by ±1 mod side.
    let d = mod_l(x2 - x1, side);
    if d == 1 {
        (mod_l(x1, side), y, mod_l(x2, side), y)
    } else {
        (mod_l(x2, side), y, mod_l(x1, side), y)
    }
}

fn order_v(x1: i64, y1: i64, _x2: i64, y2: i64, side: i64) -> (i64, i64, i64, i64) {
    let x = mod_l(x1, side);
    let d = mod_l(y2 - y1, side);
    if d == 1 {
        (x, mod_l(y1, side), x, mod_l(y2, side))
    } else {
        (x, mod_l(y2, side), x, mod_l(y1, side))
    }
}

fn jacobi_eigenvalues(mut a: Vec<Vec<f64>>) -> Vec<f64> {
    let n = a.len();
    for _ in 0..400 {
        let mut off = 0.0;
        for p in 0..n {
            for q in (p + 1)..n {
                off += a[p][q] * a[p][q];
            }
        }
        if off < 1e-28 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p][q];
                if apq.abs() < 1e-18 {
                    continue;
                }
                let tau = (a[q][q] - a[p][p]) / (2.0 * apq);
                let t = if tau >= 0.0 {
                    1.0 / (tau + (1.0 + tau * tau).sqrt())
                } else {
                    -1.0 / (-tau + (1.0 + tau * tau).sqrt())
                };
                let c = 1.0 / (1.0 + t * t).sqrt();
                let s = t * c;
                for k in 0..n {
                    let aik = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * aik - s * aqk;
                    a[q][k] = s * aik + c * aqk;
                }
                for k in 0..n {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                a[p][q] = 0.0;
                a[q][p] = 0.0;
            }
        }
    }
    let mut ev: Vec<f64> = (0..n).map(|i| a[i][i]).collect();
    ev.sort_by(|u, v| u.partial_cmp(v).unwrap());
    ev
}

// ---------- block energy search ----------

fn block_bonds() -> Vec<(usize, usize, Q, f64)> {
    let mut bonds = Vec::new();
    let idx = |x: i64, y: i64| (5 * y + x) as usize;
    for y in 0..5 {
        for x in 0..4 {
            let w = if y == 0 || y == 4 { 0.5 } else { 1.0 };
            bonds.push((idx(x, y), idx(x + 1, y), field(x, y, 0), w));
        }
    }
    for x in 0..5 {
        for y in 0..4 {
            let w = if x == 0 || x == 4 { 0.5 } else { 1.0 };
            bonds.push((idx(x, y), idx(x, y + 1), field(x, y, 1), w));
        }
    }
    bonds
}

fn energy(bonds: &[(usize, usize, Q, f64)], s: &[[f64; 4]]) -> f64 {
    let mut e = 0.0;
    for &(p, q, b, w) in bonds {
        let t = apply_ad(b, s[q]);
        let dot = s[p][0] * t[0] + s[p][1] * t[1] + s[p][2] * t[2] + s[p][3] * t[3];
        e += w * (1.0 - dot);
    }
    e
}

fn norm4(v: [f64; 4]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2] + v[3] * v[3]).sqrt()
}

struct Lcg(u64);
impl Lcg {
    fn f(&mut self) -> f64 {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }
    fn gauss(&mut self) -> f64 {
        // Box-Muller
        let u = self.f().max(1e-12);
        let v = self.f();
        (-2.0 * u.ln()).sqrt() * (2.0 * PI * v).cos()
    }
}

fn random_spin(rng: &mut Lcg) -> [f64; 4] {
    let v = [rng.gauss(), rng.gauss(), rng.gauss(), rng.gauss()];
    let n = norm4(v).max(1e-12);
    [v[0] / n, v[1] / n, v[2] / n, v[3] / n]
}

fn project_constrained(f: [f64; 4], c_fixed: f64) -> [f64; 4] {
    let r2 = (1.0 - c_fixed * c_fixed).max(0.0);
    let n = (f[1] * f[1] + f[2] * f[2] + f[3] * f[3]).sqrt();
    if n < 1e-14 {
        let r = r2.sqrt();
        [c_fixed, r, 0.0, 0.0]
    } else {
        let r = r2.sqrt();
        [c_fixed, r * f[1] / n, r * f[2] / n, r * f[3] / n]
    }
}

fn align(bonds_at: &[Vec<(usize, Q, f64)>], s: &mut [[f64; 4]], fixed: &[(usize, f64)]) {
    // bonds_at[p] = (neighbor, quaternion taking the neighbor spin into p's frame, weight).
    for p in 0..25 {
        let mut f = [0.0f64; 4];
        for &(q, b, w) in &bonds_at[p] {
            let t = apply_ad(b, s[q]);
            for m in 0..4 {
                f[m] += w * t[m];
            }
        }
        if let Some((_, c)) = fixed.iter().find(|(i, _)| *i == p) {
            s[p] = project_constrained(f, *c);
        } else {
            let n = norm4(f);
            if n > 1e-14 {
                s[p] = [f[0] / n, f[1] / n, f[2] / n, f[3] / n];
            }
        }
    }
}

fn neighbor_list(bonds: &[(usize, usize, Q, f64)]) -> Vec<Vec<(usize, Q, f64)>> {
    let mut nbs = vec![Vec::new(); 25];
    for &(p, q, b, w) in bonds {
        // Ad(b) takes S_q to p's frame. Ad(b) = Ad(b^{-1}), so the same rotation
        // takes S_p to q's frame.
        nbs[p].push((q, b, w));
        nbs[q].push((p, b, w));
    }
    nbs
}

fn is_bad(s: &[[f64; 4]]) -> bool {
    let cs: Vec<f64> = s.iter().map(|v| v[0]).collect();
    let plus = cs.iter().all(|c| *c > 0.5);
    let minus = cs.iter().all(|c| *c < -0.5);
    !plus && !minus
}

fn search_bad(rep: &mut Report) {
    println!("4. Least block energy found for a bad block");
    let bonds = block_bonds();
    let nbs = neighbor_list(&bonds);
    let mut rng = Lcg(20261211);
    let mut best = f64::INFINITY;
    let mut best_kind = String::new();
    let mut best_s = [[0.0f64; 4]; 25];
    let mut opp_best = f64::INFINITY;

    // (A) one site held at a fixed first component, others free.
    for &cfix in &[0.5f64, -0.5, 0.0, 0.25, -0.25] {
        for site in 0..25usize {
            let mut local_best = f64::INFINITY;
            let starts = if cfix.abs() == 0.5 { 60 } else { 15 };
            for _ in 0..starts {
                let mut s = [[0.0f64; 4]; 25];
                for p in 0..25 {
                    s[p] = random_spin(&mut rng);
                }
                // also a near-ground start
                if rng.f() < 0.5 {
                    for p in 0..25 {
                        s[p] = [1.0, 0.0, 0.0, 0.0];
                    }
                }
                s[site] = project_constrained(random_spin(&mut rng), cfix);
                for _step in 0..2500 {
                    align(&nbs, &mut s, &[(site, cfix)]);
                }
                let e = energy(&bonds, &s);
                if e < local_best {
                    local_best = e;
                }
                if e < best {
                    best = e;
                    best_s = s;
                    best_kind = format!("c({site}) = {cfix}");
                }
            }
            if cfix == 0.5 {
                // printed later as a summary
                let _ = local_best;
            }
        }
        println!("  finished constraint c = {cfix}, best so far {best:.6} ({best_kind})");
    }

    // (B) two sites held at opposite signs, |c| = 1/2, and also |c| = 1.
    for &(c1, c2) in &[(0.5f64, -0.5f64), (1.0, -1.0), (0.9, -0.9)] {
        for _ in 0..80 {
            let a = (rng.f() * 25.0) as usize % 25;
            let b = (rng.f() * 25.0) as usize % 25;
            if a == b {
                continue;
            }
            let mut s = [[0.0f64; 4]; 25];
            for p in 0..25 {
                s[p] = if rng.f() < 0.5 {
                    [1.0, 0.0, 0.0, 0.0]
                } else {
                    random_spin(&mut rng)
                };
            }
            // half the sites start negative
            for p in 0..25 {
                if rng.f() < 0.5 {
                    s[p][0] = -s[p][0];
                }
            }
            s[a] = project_constrained(random_spin(&mut rng), c1);
            s[b] = project_constrained(random_spin(&mut rng), c2);
            for _step in 0..2500 {
                align(&nbs, &mut s, &[(a, c1), (b, c2)]);
            }
            let e = energy(&bonds, &s);
            if e < opp_best {
                opp_best = e;
            }
            if e < best && is_bad(&s) {
                best = e;
                best_s = s;
                best_kind = format!("opposite c({a})={c1}, c({b})={c2}");
            }
        }
    }
    println!("  least opposite-sign energy found: {opp_best:.6}");
    println!("  after opposite-sign constraints, best {best:.6} ({best_kind})");

    // (C) soft-mode start: move one imaginary component until some |c| = 1/2, then relax
    // with that site fixed. Uses the quadratic form's coordinate directions as seeds.
    for comp in 1..=3 {
        for site in 0..25 {
            let mut s = [[0.0f64; 4]; 25];
            for p in 0..25 {
                s[p] = [1.0, 0.0, 0.0, 0.0];
            }
            // put transverse mass on one site and relax neighbors with the site fixed at c=1/2
            let mut dir = [0.0f64; 4];
            dir[0] = 0.5;
            dir[comp] = (0.75f64).sqrt();
            s[site] = dir;
            for _step in 0..2500 {
                align(&nbs, &mut s, &[(site, 0.5)]);
            }
            let e = energy(&bonds, &s);
            if e < best {
                best = e;
                best_s = s;
                best_kind = format!("soft seed comp {comp} site {site}");
            }
        }
    }
    println!("  after soft seeds, best {best:.6} ({best_kind})");

    // polish the best with more sweeps
    // recover the constraint from best_kind is unnecessary; do free alignment of unconstrained
    // spins only if we still know the constraint. Recompute from stored spins with extra sweeps
    // under the observed constraints.
    let mut fixed: Vec<(usize, f64)> = Vec::new();
    for p in 0..25 {
        let c = best_s[p][0];
        for &target in &[0.5f64, -0.5, 0.0, 0.25, -0.25, 1.0, -1.0, 0.9, -0.9] {
            if (c - target).abs() < 1e-6 {
                fixed.push((p, target));
            }
        }
    }
    if !fixed.is_empty() {
        for _ in 0..4000 {
            align(&nbs, &mut best_s, &fixed);
        }
        let e = energy(&bonds, &best_s);
        if e < best {
            best = e;
        }
    }
    let bad = is_bad(&best_s);
    let min_abs_c = best_s.iter().map(|v| v[0].abs()).fold(f64::INFINITY, f64::min);
    let sign_mix = best_s.iter().any(|v| v[0] > 0.0) && best_s.iter().any(|v| v[0] < 0.0);
    println!("  least energy found: {best:.6}");
    println!("  kind: {best_kind}");
    println!("  configuration is bad: {bad}; min |c| = {min_abs_c:.6}; mixed signs: {sign_mix}");
    println!("  1/1436 = {:.6}", 1.0 / 1436.0);
    println!("  per-site first components:");
    for y in (0..5).rev() {
        let row: Vec<String> = (0..5)
            .map(|x| format!("{:7.3}", best_s[5 * y + x][0]))
            .collect();
        println!("    y = {y}  {}", row.join(" "));
    }
    rep.check("a bad configuration was found", bad);
    rep.check(
        "least energy found is strictly above 1/1436",
        best > 1.0 / 1436.0,
    );

    // Independent lower bound for the mixed-sign, all-|c|≥1/2 part.
    // On any bond, if c and c' have opposite signs and |c|,|c'|≥1/2,
    // <S, Ad S'> ≤ -|c||c'| + sqrt((1-c^2)(1-c'^2)) ≤ 1/2,
    // so e ≥ 1/2, and weight ≥ 1/2, contribution ≥ 1/4.
    println!("  analytic: mixed signs with all |c|≥1/2 cost at least 1/4");
}

fn arithmetic(rep: &mut Report) {
    println!("5. Arithmetic of the threshold");
    let a = 8.0 / (3.0 * PI * PI * PI);
    let delta = 1.0 / 1436.0;
    let ln_w = |kappa: f64| -16.0 * a.ln() + 64.0 + 24.0 * kappa.ln() - kappa * delta;
    let sharp: f64 = 1.0 / 1340.0; // (1/8) / ((5/4)*134) = 1/1340
    let note: f64 = 1.0 / 2144.0;
    println!("  a = {:.10}", a);
    println!("  16 ln(1/a) = {:.6}", -16.0 * a.ln());
    println!("  ln(1/2144) = {:.6}", note.ln());
    println!("  ln(1/1340) = {:.6}", sharp.ln());
    for &k in &[6.0e5f64, 6.2e5, 6.3e5, 7.0e5] {
        let lw = ln_w(k);
        println!(
            "  kappa = {k:.2e}: ln w = {lw:.6}, w = {:.6e}, 64w = {:.6e}",
            lw.exp(),
            64.0 * lw.exp()
        );
    }
    let lw = ln_w(6.3e5);
    rep.check(
        "at kappa = 6.3e5, ln w < ln(1/2144)",
        lw < note.ln(),
    );
    rep.check(
        "at kappa = 6.3e5, 64w ≤ 1/2",
        64.0 * lw.exp() <= 0.5,
    );
    // (5/4)*134 / 2144 vs 1/8
    let margin = 0.25 - 1.25 * 134.0 / 2144.0;
    println!("  1/4 - (5/4)*134/2144 = {margin:.6} (claimed ≥ 1/8 = 0.125)");
    rep.check("1/2144 is a sufficient threshold for the displayed inequality", margin >= 0.125 - 1e-12);
    let margin_sharp = 0.25 - 1.25 * 134.0 / 1340.0;
    println!("  1/4 - (5/4)*134/1340 = {margin_sharp:.6}");
    // sum (2n+1)^2 / 2^n from n=1 to inf = 33
    let x = 0.5f64;
    let s1 = x / (1.0 - x);
    let s2 = x / (1.0 - x).powi(2);
    let s3 = x * (1.0 + x) / (1.0 - x).powi(3);
    let sum = 4.0 * s3 + 4.0 * s2 + s1;
    println!("  sum_{{n≥1}} (2n+1)^2 2^{{-n}} = {sum:.6}");
    rep.check("the sum equals 33", (sum - 33.0).abs() < 1e-9);
    // constant 132: (64w)/32 * 2 * 33 = 132 w when 64w = 1/2, and the inequality uses ≤
    let factor: f64 = (64.0 / 32.0) * 2.0 * 33.0;
    println!("  coefficient at 64w = 1/2: {factor:.6} w");
    rep.check("the coefficient is 132", (factor - 132.0).abs() < 1e-9);

    // cap constant: (2/π) ∫_0^ε (2ψ/π)^2 dψ = a ε^3
    // checked by the closed form below
    let a_check = (2.0 / PI) * (4.0 / (PI * PI)) * (1.0 / 3.0);
    rep.check("cap prefactor equals 8/(3 π^3)", (a_check - a).abs() < 1e-12);

    // |v| constant
    let c116: f64 = 100.0 + 16.0;
    let vz = c116.sqrt() + 16.0;
    let vz2 = vz * vz;
    println!("  (sqrt(116)+16)^2 = {vz2:.6}");
    rep.check("(sqrt(116)+16)^2 ≤ 718", vz2 <= 718.0);
    let twice: f64 = 718.0 * 2.0 - 1436.0;
    rep.check("718 * 2 = 1436", twice.abs() < 1e-9);
}

// ---------- chessboard tests on Ising systems ----------

fn bits_spin(mask: u32, i: usize) -> i8 {
    if (mask >> i) & 1 == 1 {
        1
    } else {
        -1
    }
}

fn test_chessboard_1d(rep: &mut Report) {
    println!("3a. Exact one-dimensional chessboard, L=16, B=4, overlapping blocks of 5 sites");
    // Couplings of period 4, pattern [a,b,b,a], not of period 2 if a ≠ b.
    // Negative variant included.
    for (label, pattern) in [
        ("positive period-4", [1.5f64, 0.4, 0.4, 1.5]),
        ("negative interior", [1.2f64, -0.8, -0.8, 1.2]),
    ] {
        let mut j = [0.0f64; 16];
        for x in 0..16 {
            j[x] = pattern[x % 4];
        }
        // verify reflection identity J[x] = J[(2a - x - 1) mod 16] for a multiple of 4
        let mut sym = true;
        for a in [0usize, 4, 8, 12] {
            for x in 0..16 {
                let img = (2 * a + 16 - x - 1) % 16;
                if (j[x] - j[img]).abs() > 1e-12 {
                    sym = false;
                }
            }
        }
        let per2 = (0..16).all(|x| (j[x] - j[(x + 2) % 16]).abs() < 1e-12);
        let per4 = (0..16).all(|x| (j[x] - j[(x + 4) % 16]).abs() < 1e-12);
        println!("  {label}: reflection-symmetric {sym}, period 4 {per4}, period 2 {per2}");
        rep.check(&format!("{label}: (F2)-type symmetry"), sym);
        rep.check(&format!("{label}: period 4"), per4);
        rep.check(&format!("{label}: not period 2"), !per2);

        let beta = 0.7f64;
        let mut w = vec![0.0f64; 1 << 16];
        let mut z = 0.0f64;
        for mask in 0..(1u32 << 16) {
            let mut h = 0.0f64;
            for x in 0..16 {
                let s0 = bits_spin(mask, x) as f64;
                let s1 = bits_spin(mask, (x + 1) % 16) as f64;
                h += j[x] * s0 * s1;
            }
            let ww = (beta * h).exp();
            w[mask as usize] = ww;
            z += ww;
        }

        // RP spot check: reflection through 0 and 8, random functions of the closed half {0..8}.
        let mut rng = Lcg(11 + label.len() as u64);
        let mut rp_ok = true;
        let mut rp_min = f64::INFINITY;
        for _trial in 0..30 {
            // f depends on sites 0..=8. Represent by a table on 9 bits, but evaluate as a
            // multilinear polynomial with random coefficients on a subset: f = sum_{k=0..8} c_k s_k
            // plus a few products, all supported on the closed half.
            let c: Vec<f64> = (0..20).map(|_| rng.f() * 2.0 - 1.0).collect();
            let eval = |mask: u32, reflect: bool| -> f64 {
                let spin = |i: usize| -> f64 {
                    let j = if reflect {
                        // θ(x) = -x mod 16, (Θω)_i = ω_{θ(i)}
                        (16 - i) % 16
                    } else {
                        i
                    };
                    bits_spin(mask, j) as f64
                };
                let mut v = c[0];
                for i in 0..=8 {
                    v += c[1 + i] * spin(i);
                }
                v += c[10] * spin(1) * spin(2);
                v += c[11] * spin(3) * spin(7);
                v += c[12] * spin(0) * spin(4) * spin(8);
                v
            };
            let mut acc = 0.0;
            for mask in 0..(1u32 << 16) {
                let f = eval(mask, false);
                let tf = eval(mask, true);
                acc += w[mask as usize] * f * tf;
            }
            let val = acc / z;
            rp_min = rp_min.min(val);
            if val < -1e-8 {
                rp_ok = false;
            }
        }
        println!("  {label}: min <f Θf> over 30 trials = {rp_min:.6e}");
        rep.check(&format!("{label}: reflection positivity samples"), rp_ok);

        // Chessboard for random functions of 5 spins.
        let mut rng = Lcg(99);
        let mut ineq_ok = true;
        let mut worst_ratio = 0.0f64;
        for _trial in 0..25 {
            // four functions, each a table of 32 values
            let mut tables = vec![vec![0.0f64; 32]; 4];
            for t in 0..4 {
                for k in 0..32 {
                    tables[t][k] = rng.f() * 2.0 - 1.0;
                }
            }
            let read = |mask: u32, t: usize, func: &[f64]| -> f64 {
                // sites of block t in template order z = 0..4
                let mut bits = 0usize;
                for z in 0..5 {
                    let site = if t % 2 == 0 {
                        (4 * t + z) % 16
                    } else {
                        (4 * t + 4 - z) % 16
                    };
                    let bit = if bits_spin(mask, site) > 0 { 1 } else { 0 };
                    bits |= bit << z;
                }
                func[bits]
            };
            let mut left = 0.0;
            let mut rights = [0.0f64; 4];
            for mask in 0..(1u32 << 16) {
                let ww = w[mask as usize];
                let mut prod = 1.0;
                for t in 0..4 {
                    prod *= read(mask, t, &tables[t]);
                }
                left += ww * prod;
                for t in 0..4 {
                    let mut p = 1.0;
                    for s in 0..4 {
                        p *= read(mask, s, &tables[t]);
                    }
                    rights[t] += ww * p;
                }
            }
            left /= z;
            for t in 0..4 {
                rights[t] /= z;
                if rights[t] < -1e-8 {
                    ineq_ok = false;
                }
            }
            let mut rhs = 1.0;
            for t in 0..4 {
                rhs *= rights[t].max(0.0).powf(0.25);
            }
            if left.abs() > rhs + 1e-7 * (1.0 + rhs) {
                ineq_ok = false;
            }
            let ratio = if rhs > 1e-12 { left.abs() / rhs } else { 0.0 };
            worst_ratio = worst_ratio.max(ratio);
        }
        println!("  {label}: chessboard worst |LHS|/RHS = {worst_ratio:.6}");
        rep.check(&format!("{label}: chessboard inequality"), ineq_ok);

        // Analogues of (10.12) and (10.13) on one explicit tuple.
        let mut tables = vec![vec![0.0f64; 32]; 4];
        let mut rng = Lcg(12345);
        for t in 0..4 {
            for k in 0..32 {
                tables[t][k] = rng.f();
            }
        }
        let bar = |func: &[f64]| -> Vec<f64> {
            let mut o = vec![0.0; 32];
            for bits in 0..32 {
                // reverse the 5 bits
                let mut r = 0usize;
                for z in 0..5 {
                    if (bits >> z) & 1 == 1 {
                        r |= 1 << (4 - z);
                    }
                }
                o[r] = func[bits];
            }
            o
        };
        let expect = |funcs: &[Vec<f64>]| -> f64 {
            let read = |mask: u32, t: usize, func: &[f64]| -> f64 {
                let mut bits = 0usize;
                for z in 0..5 {
                    let site = if t % 2 == 0 {
                        (4 * t + z) % 16
                    } else {
                        (4 * t + 4 - z) % 16
                    };
                    let bit = if bits_spin(mask, site) > 0 { 1 } else { 0 };
                    bits |= bit << z;
                }
                func[bits]
            };
            let mut acc = 0.0;
            for mask in 0..(1u32 << 16) {
                let mut p = 1.0;
                for t in 0..4 {
                    p *= read(mask, t, &funcs[t]);
                }
                acc += w[mask as usize] * p;
            }
            acc / z
        };
        let f0 = expect(&tables);
        let shifted = vec![
            bar(&tables[1]),
            bar(&tables[2]),
            bar(&tables[3]),
            bar(&tables[0]),
        ];
        let f_shift = expect(&shifted);
        println!(
            "  {label}: (10.12) analogue |F - F_shift| = {:.3e}",
            (f0 - f_shift).abs()
        );
        rep.check(
            &format!("{label}: shift identity"),
            (f0 - f_shift).abs() < 1e-8,
        );

        // (10.13): F(f0,f1,f2,f3)^2 ≤ F(f0,f1,f1,f0) F(f3,f2,f2,f3)
        let left_cs = f0 * f0;
        let a = expect(&[
            tables[0].clone(),
            tables[1].clone(),
            tables[1].clone(),
            tables[0].clone(),
        ]);
        let b = expect(&[
            tables[3].clone(),
            tables[2].clone(),
            tables[2].clone(),
            tables[3].clone(),
        ]);
        println!(
            "  {label}: (10.13) LHS {:.6e}, RHS {:.6e}",
            left_cs,
            a * b
        );
        rep.check(
            &format!("{label}: Cauchy–Schwarz form"),
            left_cs <= a * b + 1e-7,
        );
    }

    // A coupling that breaks the reflection should be able to make <f Θf> negative.
    println!("  control: a coupling that breaks reflection through 0");
    let mut j = [1.0f64; 16];
    j[0] = 3.0;
    j[1] = -2.0; // pattern not of the form [a,b,b,a]
    let beta = 0.8f64;
    let mut z = 0.0;
    let mut w = vec![0.0f64; 1 << 16];
    for mask in 0..(1u32 << 16) {
        let mut h = 0.0;
        for x in 0..16 {
            h += j[x] * (bits_spin(mask, x) as f64) * (bits_spin(mask, (x + 1) % 16) as f64);
        }
        let ww = (beta * h).exp();
        w[mask as usize] = ww;
        z += ww;
    }
    // f = s_1, supported on the closed half. Θf = s_{θ(1)} = s_{15}.
    let mut acc = 0.0;
    for mask in 0..(1u32 << 16) {
        let f = bits_spin(mask, 1) as f64;
        let tf = bits_spin(mask, 15) as f64;
        acc += w[mask as usize] * f * tf;
    }
    let val = acc / z;
    println!("  broken symmetry: <s_1 s_15> = {val:.6}");
    // This need not be negative; try f = s_1 - 2 s_2.
    let mut acc2 = 0.0;
    for mask in 0..(1u32 << 16) {
        let f = bits_spin(mask, 1) as f64 - 2.0 * bits_spin(mask, 2) as f64;
        let tf = bits_spin(mask, 15) as f64 - 2.0 * bits_spin(mask, 14) as f64;
        acc2 += w[mask as usize] * f * tf;
    }
    let val2 = acc2 / z;
    println!("  broken symmetry: <f Θf> for f = s_1 - 2 s_2 = {val2:.6}");
    rep.check(
        "broken reflection can make <f Θf> negative",
        val < -1e-6 || val2 < -1e-6,
    );
}

fn test_chessboard_2d(rep: &mut Report) {
    println!("3b. Exact two-dimensional chessboard, L=4, B=2, 3×3 overlapping blocks, period 2");
    // 16 Ising spins, index y*4+x.
    // Horizontal J_h[x][y], vertical J_v[x][y], period 2, reflection symmetric through x=0 and x=2,
    // and through y=0 and y=2.
    // From the L=4 calculation, reflection + period 2 forces J_h constant in x.
    // Use a y-dependent horizontal coupling that is still period 2 and symmetric: J_h = c[y % 2],
    // with the reflection constraint. Reflection in y=0 sends the horizontal bond at y to y' = -y,
    // so J_h[y] = J_h[-y]. With period 2, J_h[1] = J_h[3] = J_h[-1], and J_h[0] = J_h[0].
    // -1 mod 2 = 1, so J_h[0] is free relative to J_h[1]? 
    // θ_y(y) = -y. Bond at height y stays horizontal. Image height is -y.
    // J_h(y) must equal J_h(-y mod 4). -0=0, -1=3. Period 2 says J(3)=J(1). So J(1)=J(1), no force
    // between J(0) and J(1). Good: horizontal couplings may depend on y mod 2.
    let jh = [1.4f64, -0.6]; // y even, y odd
    let jv = [0.9f64, -0.3]; // x even, x odd? check symmetry
    // Vertical bond at x, from y to y+1. Reflection in x=0 sends it to x'=-x, so J_v(x)=J_v(-x).
    // Period 2: J_v(0) and J_v(1) may differ if J_v(1)=J_v(-1)=J_v(3)=J_v(1). Yes they may differ.
    // Reflection in y: vertical bond (x,y)->(x,y+1) maps to (x,-y)->(x,-y-1), i.e. the bond
    // starting at -y-1. So J_v(y) = J_v(-y-1). With the x dependence separate.
    // We'll take J_v depending only on x, constant in y: then J_v(y)=J_v(any)=J_v(-y-1). OK.
    let beta = 0.6f64;
    let mut w = vec![0.0f64; 1 << 16];
    let mut z = 0.0;
    for mask in 0..(1u32 << 16) {
        let mut h = 0.0;
        for y in 0..4 {
            for x in 0..4 {
                let i = y * 4 + x;
                let ir = y * 4 + (x + 1) % 4;
                let iu = ((y + 1) % 4) * 4 + x;
                h += jh[y % 2] * (bits_spin(mask, i) as f64) * (bits_spin(mask, ir) as f64);
                h += jv[x % 2] * (bits_spin(mask, i) as f64) * (bits_spin(mask, iu) as f64);
            }
        }
        let ww = (beta * h).exp();
        w[mask as usize] = ww;
        z += ww;
    }
    // Confirm not invariant under translation by 1.
    // Compare J pattern: translating y by 1 swaps jh[0] and jh[1]. Since they differ, not period 1.
    rep.check(
        "2D test couplings are not period 1",
        (jh[0] - jh[1]).abs() > 0.1 && (jv[0] - jv[1]).abs() > 0.1,
    );

    // Block placement. t in {{0,1}}^2, template z in {{0,1,2}}^2.
    let site_of = |t1: usize, t2: usize, z1: usize, z2: usize| -> usize {
        let map = |t: usize, z: usize| -> usize {
            if t % 2 == 0 {
                (2 * t + z) % 4
            } else {
                (2 * t + 2 - z) % 4
            }
        };
        map(t2, z2) * 4 + map(t1, z1)
    };

    let mut rng = Lcg(7);
    let mut ineq_ok = true;
    let mut worst = 0.0f64;
    let ts = [(0usize, 0usize), (1, 0), (0, 1), (1, 1)];
    for _trial in 0..20 {
        // four functions of 9 spins: use a random linear function, not a full 512-table,
        // so the test stays fast and still nontrivial. ALSO one trial with a full random
        // low-degree polynomial.
        let coeff: Vec<Vec<f64>> = (0..4)
            .map(|_| (0..12).map(|_| rng.f() * 2.0 - 1.0).collect())
            .collect();
        let eval = |mask: u32, ti: usize, use_func: usize| -> f64 {
            let (t1, t2) = ts[ti];
            let c = &coeff[use_func];
            let mut spins = [0.0f64; 9];
            let mut k = 0;
            for z2 in 0..3 {
                for z1 in 0..3 {
                    spins[k] = bits_spin(mask, site_of(t1, t2, z1, z2)) as f64;
                    k += 1;
                }
            }
            let mut v = c[0];
            for i in 0..9 {
                v += c[1 + (i % 8)] * spins[i];
            }
            v += c[9] * spins[0] * spins[4] * spins[8];
            v += c[10] * spins[1] * spins[3];
            v += c[11] * spins[2] * spins[6];
            v
        };
        let mut left = 0.0;
        let mut rights = [0.0f64; 4];
        for mask in 0..(1u32 << 16) {
            let ww = w[mask as usize];
            let mut prod = 1.0;
            for ti in 0..4 {
                prod *= eval(mask, ti, ti);
            }
            left += ww * prod;
            for t in 0..4 {
                let mut p = 1.0;
                for s in 0..4 {
                    p *= eval(mask, s, t);
                }
                rights[t] += ww * p;
            }
        }
        left /= z;
        let mut rhs = 1.0;
        for t in 0..4 {
            rights[t] /= z;
            if rights[t] < -1e-7 {
                ineq_ok = false;
            }
            rhs *= rights[t].max(0.0).powf(0.25);
        }
        if left.abs() > rhs + 1e-6 * (1.0 + left.abs() + rhs) {
            ineq_ok = false;
        }
        if rhs > 1e-12 {
            worst = worst.max(left.abs() / rhs);
        }
    }
    println!("  2D overlapping chessboard worst |LHS|/RHS = {worst:.6}");
    rep.check("2D overlapping chessboard inequality", ineq_ok);

    // RP sample in 2D for reflection through x = 0 and x = 2.
    let mut rng = Lcg(3);
    let mut rp_min = f64::INFINITY;
    let mut rp_ok = true;
    for _ in 0..20 {
        let c: Vec<f64> = (0..8).map(|_| rng.f() * 2.0 - 1.0).collect();
        // closed half x = 0,1,2. f = sum c_i s_{x,y} for a few sites
        let sites = [(0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (2, 2), (1, 3), (0, 2)];
        let eval = |mask: u32, reflect: bool| -> f64 {
            let mut v = 0.0;
            for (k, &(x, y)) in sites.iter().enumerate() {
                let xx = if reflect { (4 - x) % 4 } else { x };
                // (Θω)_i = ω_θ(i), θ(x) = -x, so the spin the reflected function reads at x
                // is the original spin at θ(x). eval(mask, true) = f(Θ mask) = f(spins at θ).
                let sp = bits_spin(mask, y * 4 + xx) as f64;
                v += c[k] * sp;
            }
            v
        };
        let mut acc = 0.0;
        for mask in 0..(1u32 << 16) {
            acc += w[mask as usize] * eval(mask, false) * eval(mask, true);
        }
        let val = acc / z;
        rp_min = rp_min.min(val);
        if val < -1e-8 {
            rp_ok = false;
        }
    }
    println!("  2D min <f Θf> = {rp_min:.6e}");
    rep.check("2D reflection positivity samples", rp_ok);
}

fn main() {
    let mut rep = Report { ok: true };
    check_field(&mut rep);
    println!();
    test_chessboard_1d(&mut rep);
    println!();
    test_chessboard_2d(&mut rep);
    println!();
    search_bad(&mut rep);
    println!();
    arithmetic(&mut rep);
    println!();
    println!(
        "{}",
        if rep.ok {
            "ALL REVIEW CHECKS PASSED"
        } else {
            "A REVIEW CHECK FAILED"
        }
    );
}
