//! Combinatorial checks: axis-adversary gates on {0,1}^4, and crossings.
//! Standard library only, one thread. Exact integer / modular arithmetic.

fn gcd_i128(mut a: i128, mut b: i128) -> i128 {
    if a < 0 {
        a = -a;
    }
    if b < 0 {
        b = -b;
    }
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn egcd(a: i128, b: i128) -> (i128, i128, i128) {
    if b == 0 {
        let s = if a >= 0 { 1 } else { -1 };
        (a.abs(), s, 0)
    } else {
        let (g, x, y) = egcd(b, a % b);
        (g, y, x - (a / b) * y)
    }
}

fn mod_inv(a: i128, m: i128) -> i128 {
    let (g, x, _) = egcd(a % m, m);
    if g != 1 {
        panic!("not invertible");
    }
    (x % m + m) % m
}

fn bit_point(i: usize) -> [i8; 4] {
    let mut p = [0i8; 4];
    for k in 0..4 {
        p[k] = ((i >> k) & 1) as i8;
    }
    p
}

fn entry_a(i: usize, j: usize) -> i64 {
    let mut nz = 0;
    for k in 0..4 {
        if ((i >> k) & 1) != ((j >> k) & 1) {
            nz += 1;
        }
    }
    match nz {
        0 => 16,
        1 => 4,
        2 => 0,
        _ => -1,
    }
}

/// Returns (det mod p, sigma mod p) with sigma = 1^T adj(A) 1, or None if singular mod p.
fn ge(idxs: &[usize], p: i128) -> Option<(i128, i128)> {
    let n = idxs.len();
    let mut a = vec![vec![0i128; n]; n];
    for i in 0..n {
        for j in 0..n {
            let mut v = entry_a(idxs[i], idxs[j]) as i128 % p;
            if v < 0 {
                v += p;
            }
            a[i][j] = v;
        }
    }
    let mut rhs = vec![1i128; n];
    let mut det: i128 = 1;
    let mut sign: i128 = 1;
    for k in 0..n {
        let mut piv = k;
        while piv < n && a[piv][k] == 0 {
            piv += 1;
        }
        if piv == n {
            return None;
        }
        if piv != k {
            a.swap(k, piv);
            rhs.swap(k, piv);
            sign = -sign;
        }
        let pivv = a[k][k];
        det = det * pivv % p;
        let inv = mod_inv(pivv, p);
        for i in (k + 1)..n {
            let f = a[i][k] * inv % p;
            if f == 0 {
                continue;
            }
            for j in k..n {
                a[i][j] -= f * a[k][j];
                a[i][j] %= p;
                if a[i][j] < 0 {
                    a[i][j] += p;
                }
            }
            rhs[i] -= f * rhs[k];
            rhs[i] %= p;
            if rhs[i] < 0 {
                rhs[i] += p;
            }
        }
    }
    let mut x = vec![0i128; n];
    for i in (0..n).rev() {
        let mut s = rhs[i];
        for j in (i + 1)..n {
            s -= a[i][j] * x[j];
            s %= p;
        }
        if s < 0 {
            s += p;
        }
        x[i] = s * mod_inv(a[i][i], p) % p;
    }
    let mut sumx = 0i128;
    for v in x {
        sumx = (sumx + v) % p;
    }
    det = det * sign % p;
    if det < 0 {
        det += p;
    }
    let sigma = sumx * det % p;
    Some((det, sigma))
}

fn add_mod(mut a: i128, mut b: i128, m: i128) -> i128 {
    if a < 0 {
        a += m;
    }
    if b < 0 {
        b += m;
    }
    if a >= m - b {
        a - (m - b)
    } else {
        a + b
    }
}

fn mul_mod(mut a: i128, mut b: i128, m: i128) -> i128 {
    if a < 0 {
        a += m;
    }
    if b < 0 {
        b += m;
    }
    let mut acc = 0i128;
    while b > 0 {
        if b & 1 == 1 {
            acc = add_mod(acc, a, m);
        }
        a = add_mod(a, a, m);
        b >>= 1;
    }
    acc
}

fn crt4(rs: [i128; 4], ms: [i128; 4]) -> i128 {
    let mut mtot: i128 = 1;
    for m in ms {
        mtot = mtot.checked_mul(m).expect("mod product");
    }
    let mut acc: i128 = 0;
    for i in 0..4 {
        let mi = mtot / ms[i];
        let inv = mod_inv(mi % ms[i], ms[i]);
        let term = mul_mod(mul_mod(rs[i] % ms[i], mi, mtot), inv, mtot);
        acc = add_mod(acc, term, mtot);
    }
    if acc > mtot / 2 {
        acc -= mtot;
    }
    acc
}

fn gamma_fraction(mask: u16, primes: [i128; 4]) -> Result<(i128, i128), &'static str> {
    let idxs: Vec<usize> = (0..16).filter(|i| (mask >> i) & 1 == 1).collect();
    let n = idxs.len() as i128;
    let mut dets = [0i128; 4];
    let mut sigs = [0i128; 4];
    for t in 0..4 {
        match ge(&idxs, primes[t]) {
            Some((d, s)) => {
                dets[t] = d;
                sigs[t] = s;
            }
            None => return Err("singular-mod-p"),
        }
    }
    let det = crt4(dets, primes);
    let sigma = crt4(sigs, primes);
    if det <= 0 || sigma <= 0 {
        return Err("nonpositive");
    }
    // gamma = n * det / (16 * sigma)
    let num = n * det;
    let den = 16 * sigma;
    let g = gcd_i128(num, den);
    Ok((num / g, den / g))
}

fn fails_seven_eighths(num: i128, den: i128) -> bool {
    // num/den < 7/8, both positive. Products fit in u128 for these matrices:
    // num <= 16 * 2^100, den <= 16 * 2^102 after cancel, still may be large.
    let a = (num as u128).checked_mul(8);
    let b = (den as u128).checked_mul(7);
    match (a, b) {
        (Some(a), Some(b)) => a < b,
        _ => panic!("7/8 compare overflow num {} den {}", num, den),
    }
}

fn frac_lt(n1: i128, d1: i128, n2: i128, d2: i128) -> bool {
    match ((n1 as u128).checked_mul(d2 as u128), (n2 as u128).checked_mul(d1 as u128)) {
        (Some(a), Some(b)) => a < b,
        _ => (n1 as f64) / (d1 as f64) < (n2 as f64) / (d2 as f64),
    }
}

fn subcube_mask(dim_mask: u8) -> u16 {
    // coordinates in dim_mask vary, others fixed 0. Full subcube at the origin.
    let mut m = 0u16;
    for i in 0..16 {
        let mut ok = true;
        for k in 0..4 {
            if (dim_mask >> k) & 1 == 0 && (i >> k) & 1 == 1 {
                ok = false;
            }
        }
        if ok {
            m |= 1 << i;
        }
    }
    m
}

fn diag_mask(s: usize) -> u16 {
    // {0, e} with e the first s coordinates.
    let mut e = 0usize;
    for k in 0..s {
        e |= 1 << k;
    }
    (1u16 << 0) | (1u16 << e)
}

fn describe(mask: u16) -> String {
    let mut parts = Vec::new();
    for i in 0..16 {
        if (mask >> i) & 1 == 1 {
            let p = bit_point(i);
            parts.push(format!("({},{},{},{})", p[0], p[1], p[2], p[3]));
        }
    }
    parts.join(" ")
}

fn check_subsets() {
    // Backup primes used only if a primary prime divides det. Primary set first.
    let primes = [2147483647i128, 1000000007, 1000000009, 998244353];
    let backup = [1000000021i128, 1000000033, 1000000087, 1000000093];
    // primality not rechecked; these are standard. A wrong prime would fail the single-point test.
    let one = gamma_fraction(1, primes).expect("point");
    println!("single point gamma {}/{} (want 1/1)", one.0, one.1);
    assert_eq!(one, (1, 1));

    println!("subcubes:");
    for d in 0..5 {
        let mut dm = 0u8;
        for k in 0..d {
            dm |= 1 << k;
        }
        let m = subcube_mask(dm);
        let g = gamma_fraction(m, primes).expect("subcube");
        println!("  dim {} size {} gamma {}/{}", d, 1 << d, g.0, g.1);
    }
    println!("diagonal pairs:");
    for s in 1..=4 {
        let m = diag_mask(s);
        let g = gamma_fraction(m, primes).expect("diag");
        println!("  s={} gamma {}/{} points {}", s, g.0, g.1, describe(m));
    }

    let mut n_ok = 0i32;
    let mut n_sing = 0i32;
    let mut n_fail = 0i32;
    let mut n_eq = 0i32;
    let mut min_num = 1i128;
    let mut min_den = 1i128;
    let mut min_mask = 0u16;
    let mut bad_examples = Vec::new();
    for mask in 1u32..65536 {
        let m = mask as u16;
        let g = match gamma_fraction(m, primes) {
            Ok(g) => g,
            Err("singular-mod-p") => match gamma_fraction(m, backup) {
                Ok(g) => g,
                Err(e) => {
                    n_sing += 1;
                    if n_sing <= 8 {
                        println!("SINGULAR mask {} err {} {}", m, e, describe(m));
                    }
                    // A singular PSD section can drop the gate to 0. Count as failure
                    // until the kernel test says 1 is orthogonal to the kernel.
                    n_fail += 1;
                    bad_examples.push(m);
                    continue;
                }
            },
            Err(e) => {
                println!("unexpected {} on mask {}", e, m);
                n_fail += 1;
                continue;
            }
        };
        if (g.0 as u128).checked_mul(8) == (g.1 as u128).checked_mul(7) {
            n_eq += 1;
        }
        if fails_seven_eighths(g.0, g.1) {
            n_fail += 1;
            if bad_examples.len() < 8 {
                println!("FAIL {}/{} mask {} {}", g.0, g.1, m, describe(m));
                bad_examples.push(m);
            }
        } else {
            n_ok += 1;
        }
        // track minimum: g < min iff num/den < min_num/min_den
        if frac_lt(g.0, g.1, min_num, min_den) {
            min_num = g.0;
            min_den = g.1;
            min_mask = m;
        }
    }
    println!(
        "subsets: ok {} singular {} fail-below {} exactly-7/8 {}",
        n_ok, n_sing, n_fail, n_eq
    );
    println!(
        "minimum gamma {}/{} = {:.10} at {}",
        min_num,
        min_den,
        min_num as f64 / min_den as f64,
        describe(min_mask)
    );
    println!(
        "minimum >= 7/8? {}",
        !fails_seven_eighths(min_num, min_den)
    );
}

fn atoms(x: i8, y: i8) -> Vec<Vec<i8>> {
    if x == y {
        vec![vec![x - 1, x], vec![x], vec![x, x + 1]]
    } else if (x - y).abs() == 1 {
        vec![vec![x, y]]
    } else {
        vec![]
    }
}

fn has_uncovered_crossing(pts: &[[i8; 4]]) -> bool {
    let n = pts.len();
    for ia in 0..n {
        for ib in 0..n {
            if ia == ib {
                continue;
            }
            let a = pts[ia];
            let b = pts[ib];
            for mu in 0..4 {
                for nu in 0..4 {
                    if mu == nu {
                        continue;
                    }
                    for sa in [-1i8, 1] {
                        for sb in [-1i8, 1] {
                            if b[mu] != a[mu] + sa || a[nu] != b[nu] + sb {
                                continue;
                            }
                            let mut meet = true;
                            let mut free = [0usize; 2];
                            let mut nf = 0;
                            for s in 0..4 {
                                if s == mu || s == nu {
                                    continue;
                                }
                                if (a[s] - b[s]).abs() > 1 {
                                    meet = false;
                                    break;
                                }
                                free[nf] = s;
                                nf += 1;
                            }
                            if !meet || nf != 2 {
                                continue;
                            }
                            let atoms0 = atoms(a[free[0]], b[free[0]]);
                            let atoms1 = atoms(a[free[1]], b[free[1]]);
                            if atoms0.is_empty() || atoms1.is_empty() {
                                continue;
                            }
                            let mut all_hit = true;
                            'atoms: for p0 in &atoms0 {
                                for p1 in &atoms1 {
                                    let mut hit = false;
                                    for c in pts {
                                        if c[mu] != b[mu] || c[nu] != a[nu] {
                                            continue;
                                        }
                                        if p0.contains(&c[free[0]]) && p1.contains(&c[free[1]]) {
                                            hit = true;
                                            break;
                                        }
                                    }
                                    if !hit {
                                        all_hit = false;
                                        break 'atoms;
                                    }
                                }
                            }
                            if !all_hit {
                                return true;
                            }
                        }
                    }
                }
            }
        }
    }
    false
}

fn is_box(pts: &[[i8; 4]]) -> bool {
    if pts.is_empty() {
        return true;
    }
    let mut lo = [i8::MAX; 4];
    let mut hi = [i8::MIN; 4];
    for p in pts {
        for k in 0..4 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let mut expect = 1i32;
    for k in 0..4 {
        let len = (hi[k] - lo[k] + 1) as i32;
        let mut seen = vec![false; len as usize];
        for p in pts {
            let ix = (p[k] - lo[k]) as usize;
            if ix >= seen.len() {
                return false;
            }
            seen[ix] = true;
        }
        if seen.iter().any(|s| !s) {
            return false;
        }
        expect *= len;
    }
    pts.len() as i32 == expect
}

fn connected(pts: &[[i8; 4]]) -> bool {
    if pts.is_empty() {
        return true;
    }
    let n = pts.len();
    let mut seen = vec![false; n];
    let mut stack = vec![0usize];
    seen[0] = true;
    let mut cnt = 1usize;
    while let Some(i) = stack.pop() {
        for j in 0..n {
            if seen[j] {
                continue;
            }
            let mut mx = 0i8;
            for k in 0..4 {
                mx = mx.max((pts[i][k] - pts[j][k]).abs());
            }
            if mx <= 1 {
                seen[j] = true;
                cnt += 1;
                stack.push(j);
            }
        }
    }
    cnt == n
}

fn push_unique(pts: &mut Vec<[i8; 4]>, p: [i8; 4]) {
    if !pts.contains(&p) {
        pts.push(p);
    }
}

fn check_crossings() {
    // Sanity.
    let one = vec![[0, 0, 0, 0]];
    assert!(is_box(&one) && !has_uncovered_crossing(&one));
    let adj = vec![[0, 0, 0, 0], [1, 0, 0, 0]];
    assert!(is_box(&adj) && connected(&adj) && !has_uncovered_crossing(&adj));
    let diag = vec![[0, 0, 0, 0], [1, 1, 0, 0]];
    assert!(!is_box(&diag) && connected(&diag) && has_uncovered_crossing(&diag));
    let lshape = vec![[0, 0, 0, 0], [1, 0, 0, 0], [0, 1, 0, 0]];
    assert!(!is_box(&lshape) && connected(&lshape) && has_uncovered_crossing(&lshape));
    let square = vec![
        [0, 0, 0, 0],
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [1, 1, 0, 0],
    ];
    assert!(is_box(&square) && !has_uncovered_crossing(&square));
    println!("crossing sanity (point, adjacent, diagonal, L, square): passed");

    let mut cex_covered_nonbox = 0i32;
    let mut cex_box_uncovered = 0i32;
    let mut n_box = 0i32;
    let mut n_nonbox = 0i32;
    for mask in 1u32..65536 {
        let pts: Vec<[i8; 4]> = (0..16)
            .filter(|i| (mask >> i) & 1 == 1)
            .map(bit_point)
            .collect();
        let bx = is_box(&pts);
        let unc = has_uncovered_crossing(&pts);
        if bx {
            n_box += 1;
            if unc {
                cex_box_uncovered += 1;
                if cex_box_uncovered <= 5 {
                    println!("BOX with uncovered crossing: {:?}", pts);
                }
            }
        } else {
            n_nonbox += 1;
            // every nonempty subset of {0,1}^4 is max-norm connected
            if !unc {
                cex_covered_nonbox += 1;
                if cex_covered_nonbox <= 5 {
                    println!("covered non-box: {:?}", pts);
                }
            }
        }
    }
    println!(
        "{{0,1}}^4: boxes {} (want 81) nonboxes {} covered-nonbox {} box-uncovered {}",
        n_box, n_nonbox, cex_covered_nonbox, cex_box_uncovered
    );

    // All subsets of size <= 3 in {0,1,2}^4.
    let grid: Vec<[i8; 4]> = {
        let mut g = Vec::new();
        for x in 0..3 {
            for y in 0..3 {
                for z in 0..3 {
                    for w in 0..3 {
                        g.push([x, y, z, w]);
                    }
                }
            }
        }
        g
    };
    assert_eq!(grid.len(), 81);
    let mut cex1 = 0i32;
    let mut tested = 0i32;
    // size 1
    for p in &grid {
        tested += 1;
        let pts = vec![*p];
        if has_uncovered_crossing(&pts) || !is_box(&pts) {
            cex1 += 1;
        }
    }
    // size 2
    for i in 0..81 {
        for j in (i + 1)..81 {
            tested += 1;
            let pts = vec![grid[i], grid[j]];
            let bx = is_box(&pts);
            let unc = has_uncovered_crossing(&pts);
            let conn = connected(&pts);
            if conn && ((bx && unc) || (!bx && !unc)) {
                cex1 += 1;
                if cex1 <= 5 {
                    println!("size2 cex box {} unc {} {:?}", bx, unc, pts);
                }
            }
        }
    }
    // size 3
    for i in 0..81 {
        for j in (i + 1)..81 {
            for k in (j + 1)..81 {
                tested += 1;
                let pts = vec![grid[i], grid[j], grid[k]];
                let bx = is_box(&pts);
                let unc = has_uncovered_crossing(&pts);
                let conn = connected(&pts);
                if conn && ((bx && unc) || (!bx && !unc)) {
                    cex1 += 1;
                    if cex1 <= 8 {
                        println!("size3 cex box {} unc {} {:?}", bx, unc, pts);
                    }
                }
            }
        }
    }
    println!("size<=3 in {{0,1,2}}^4 tested {} counterexamples {}", tested, cex1);

    // All interval boxes inside {0,1,2}^4.
    let intervals: Vec<Vec<i8>> = vec![
        vec![0],
        vec![1],
        vec![2],
        vec![0, 1],
        vec![1, 2],
        vec![0, 1, 2],
    ];
    let mut box_bad = 0i32;
    let mut nboxes = 0i32;
    for a in &intervals {
        for b in &intervals {
            for c in &intervals {
                for d in &intervals {
                    let mut pts = Vec::new();
                    for &x in a {
                        for &y in b {
                            for &z in c {
                                for &w in d {
                                    pts.push([x, y, z, w]);
                                }
                            }
                        }
                    }
                    nboxes += 1;
                    if !is_box(&pts) || has_uncovered_crossing(&pts) {
                        box_bad += 1;
                        if box_bad <= 3 {
                            println!("interval box failed, size {}", pts.len());
                        }
                    }
                }
            }
        }
    }
    println!("interval boxes {} bad {}", nboxes, box_bad);

    // Box minus one point, and box plus one grid point.
    let mut pm_bad = 0i32;
    let mut pm_tested = 0i32;
    for a in &intervals {
        for b in &intervals {
            for c in &intervals {
                for d in &intervals {
                    let mut pts = Vec::new();
                    for &x in a {
                        for &y in b {
                            for &z in c {
                                for &w in d {
                                    pts.push([x, y, z, w]);
                                }
                            }
                        }
                    }
                    if pts.len() >= 2 {
                        for i in 0..pts.len() {
                            let mut q = pts.clone();
                            q.remove(i);
                            pm_tested += 1;
                            if !connected(&q) {
                                continue;
                            }
                            let bx = is_box(&q);
                            let unc = has_uncovered_crossing(&q);
                            if (bx && unc) || (!bx && !unc) {
                                pm_bad += 1;
                            }
                        }
                    }
                    for p in &grid {
                        if pts.contains(p) {
                            continue;
                        }
                        let mut q = pts.clone();
                        q.push(*p);
                        pm_tested += 1;
                        if !connected(&q) {
                            continue;
                        }
                        let bx = is_box(&q);
                        let unc = has_uncovered_crossing(&q);
                        if (bx && unc) || (!bx && !unc) {
                            pm_bad += 1;
                            if pm_bad <= 5 {
                                println!("plus-point cex box {} size {}", bx, q.len());
                            }
                        }
                    }
                }
            }
        }
    }
    println!("box ± one point tested {} counterexamples {}", pm_tested, pm_bad);

    // Random connected sets grown inside the grid.
    let mut rng = 0x1234_5678_u64;
    let mut next = || {
        rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
        rng
    };
    let mut rand_bad = 0i32;
    let trials = 4000i32;
    for t in 0..trials {
        let seed = (next() as usize) % 81;
        let mut pts = vec![grid[seed]];
        let target = 4 + (next() as usize % 7);
        let mut guard = 0;
        while pts.len() < target && guard < 40 {
            guard += 1;
            let base = pts[(next() as usize) % pts.len()];
            let mut p = base;
            let coord = (next() as usize) % 4;
            let step = if next() % 2 == 0 { -1 } else { 1 };
            p[coord] += step;
            if (0..3).contains(&p[coord]) {
                push_unique(&mut pts, p);
            }
        }
        if !connected(&pts) {
            continue;
        }
        let bx = is_box(&pts);
        let unc = has_uncovered_crossing(&pts);
        if (bx && unc) || (!bx && !unc) {
            rand_bad += 1;
            if rand_bad <= 5 {
                println!("random cex t {} box {} size {}", t, bx, pts.len());
            }
        }
    }
    println!("random connected trials {} counterexamples {}", trials, rand_bad);
    let _ = cex1;
}

fn main() {
    println!("=== {{0,1}}^4 gates ===");
    check_subsets();
    println!("=== crossings ===");
    check_crossings();
}
