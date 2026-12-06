//! Exact checks for the review of YM-R69b (request R-13).
//!
//! 1. Separated two-plaquette Z2 word on a periodic two-dimensional layer: exact polynomial
//!    identities in z = exp(-2 beta), by enumeration of all link configurations, for several
//!    layer sizes and marked pairs (adjacent and far apart).
//! 2. Exact block renormalization of the same layer model: the law of the coarse links equals the
//!    coarse Wilson law with tanh-coefficient s^q (q fine plaquettes per coarse plaquette), with
//!    no dependence on the torus size and none on the coarse holonomies around the torus.
//! 3. The first-step residual of the scalar example compared with the native cap 1/64, and a
//!    rescaled pair of offsets that meets the cap while keeping distinct cutoff limits.
//!
//! All polynomial arithmetic is over the integers (i128); no floating point enters items 1 and 2.

type Poly = Vec<i128>;

fn poly_mul(a: &Poly, b: &Poly) -> Poly {
    let mut c = vec![0i128; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            c[i + j] += x * y;
        }
    }
    c
}

fn trim(mut a: Poly) -> Poly {
    while a.len() > 1 && *a.last().unwrap() == 0 {
        a.pop();
    }
    a
}

/// (1 + z)^n + sign * (1 - z)^n as an integer polynomial in z.
fn plus_minus(n: usize, sign: i128) -> Poly {
    let mut binom = vec![1i128; n + 1];
    for k in 1..=n {
        binom[k] = binom[k - 1] * (n - k + 1) as i128 / k as i128;
    }
    (0..=n)
        .map(|k| {
            let alt = if k % 2 == 0 { 1 } else { -1 };
            binom[k] + sign * alt * binom[k]
        })
        .collect()
}

/// Periodic w x h layer. Link (x, y, d) has index d*w*h + y*w + x.
struct Layer {
    w: usize,
    h: usize,
}

impl Layer {
    fn links(&self) -> usize {
        2 * self.w * self.h
    }
    fn link(&self, x: usize, y: usize, d: usize) -> usize {
        d * self.w * self.h + (y % self.h) * self.w + (x % self.w)
    }
    /// Bit mask of the four links bounding the plaquette with lower-left corner (x, y).
    fn plaquette(&self, x: usize, y: usize) -> u64 {
        let bottom = self.link(x, y, 0);
        let right = self.link(x + 1, y, 1);
        let top = self.link(x, y + 1, 0);
        let left = self.link(x, y, 1);
        // Exclusive or: on a side-one torus a link can bound the same plaquette twice and cancel.
        (1u64 << bottom) ^ (1u64 << right) ^ (1u64 << top) ^ (1u64 << left)
    }
    fn plaquettes(&self) -> Vec<u64> {
        let mut out = Vec::new();
        for y in 0..self.h {
            for x in 0..self.w {
                out.push(self.plaquette(x, y));
            }
        }
        out
    }
}

fn negative(mask: u64, config: u64) -> bool {
    (mask & config).count_ones() % 2 == 1
}

/// Item 1. Returns (partition polynomial, marked polynomial) as tallies over all configurations.
fn separated_word(layer: &Layer, first: (usize, usize), second: (usize, usize)) -> (Poly, Poly) {
    let faces = layer.plaquettes();
    let area = faces.len();
    let f = layer.plaquette(first.0, first.1);
    let g = layer.plaquette(second.0, second.1);
    let mut partition = vec![0i128; area + 1];
    let mut marked = vec![0i128; area + 1];
    for config in 0u64..(1u64 << layer.links()) {
        let k = faces.iter().filter(|&&m| negative(m, config)).count();
        partition[k] += 1;
        if negative(f, config) && negative(g, config) {
            marked[k] += 1;
        }
    }
    (partition, marked)
}

fn check_separated(w: usize, h: usize, first: (usize, usize), second: (usize, usize)) -> String {
    let layer = Layer { w, h };
    let area = w * h;
    let (partition, marked) = separated_word(&layer, first, second);
    // Claimed: partition = c * E_A, marked = c * z^2 * E_{A-2}, with 2 E_n = (1+z)^n + (1-z)^n.
    let even_a = plus_minus(area, 1);
    let mut even_a2 = vec![0i128, 0];
    even_a2.extend(plus_minus(area - 2, 1));
    let c = partition[0]; // c E_A(0) = c
    for k in 0..=area {
        assert_eq!(2 * partition[k], c * even_a[k], "partition coefficient {k}");
        let target = if k < even_a2.len() { even_a2[k] } else { 0 };
        assert_eq!(2 * marked[k], c * target, "marked coefficient {k}");
    }
    format!(
        "{w}x{h} layer, marked plaquettes {first:?} and {second:?}: {} configurations, \
         fiber size {}, partition = c E_{area}(z) and marked = c z^2 E_{}(z) coefficientwise",
        1u64 << layer.links(),
        partition[0],
        area - 2
    )
}

/// Item 2. Fine layer (cx*bx) x (cy*by), coarse layer cx x cy, coarse link = product of the fine
/// links along the straight fine path of length b_d from the fine image of the coarse site.
fn check_block(cx: usize, cy: usize, bx: usize, by: usize) -> String {
    let fine = Layer { w: cx * bx, h: cy * by };
    let coarse = Layer { w: cx, h: cy };
    let faces = fine.plaquettes();
    let coarse_faces = coarse.plaquettes();
    let q = bx * by;
    let mut coarse_link_masks = vec![0u64; coarse.links()];
    for y in 0..cy {
        for x in 0..cx {
            let mut m0 = 0u64;
            for t in 0..bx {
                m0 ^= 1u64 << fine.link(x * bx + t, y * by, 0);
            }
            let mut m1 = 0u64;
            for t in 0..by {
                m1 ^= 1u64 << fine.link(x * bx, y * by + t, 1);
            }
            coarse_link_masks[coarse.link(x, y, 0)] = m0;
            coarse_link_masks[coarse.link(x, y, 1)] = m1;
        }
    }
    let ncoarse = 1usize << coarse.links();
    let mut tallies = vec![vec![0i128; faces.len() + 1]; ncoarse];
    for config in 0u64..(1u64 << fine.links()) {
        let k = faces.iter().filter(|&&m| negative(m, config)).count();
        let mut v = 0usize;
        for (j, &m) in coarse_link_masks.iter().enumerate() {
            if negative(m, config) {
                v |= 1 << j;
            }
        }
        tallies[v][k] += 1;
    }
    // Predicted coarse weight: product over coarse plaquettes of (1+z)^q + eta (1-z)^q.
    let predicted = |v: usize| -> Poly {
        let mut p: Poly = vec![1];
        for &m in &coarse_faces {
            let eta = if negative(m, v as u64) { -1 } else { 1 };
            p = poly_mul(&p, &plus_minus(q, eta));
        }
        trim(p)
    };
    let reference = trim(tallies[0].clone());
    let reference_pred = predicted(0);
    let mut zero_sectors = 0;
    for v in 0..ncoarse {
        let w = trim(tallies[v].clone());
        let pv = predicted(v);
        // Cross-multiplied equality W(v) * P(0) = W(0) * P(v): proportional with one constant.
        assert_eq!(trim(poly_mul(&w, &reference_pred)), trim(poly_mul(&reference, &pv)), "coarse sector {v}");
        if pv.iter().all(|&c| c == 0) {
            zero_sectors += 1;
        }
    }
    format!(
        "{}x{} fine -> {}x{} coarse (block {}x{}, q = {} fine plaquettes per coarse plaquette): \
         all {} coarse link configurations have weight proportional to prod_f [(1+z)^{q} + eta_f (1-z)^{q}] \
         with one constant ({} sectors have zero weight)",
        cx * bx,
        cy * by,
        cx,
        cy,
        bx,
        by,
        q,
        ncoarse,
        zero_sectors
    )
}

fn main() {
    println!("1. Separated two-plaquette word, exact polynomial identities");
    for (w, h, first, second) in [
        (2, 3, (0, 0), (1, 0)),
        (2, 3, (0, 0), (1, 2)),
        (3, 3, (0, 0), (1, 0)),
        (3, 3, (0, 0), (2, 2)),
        (4, 2, (0, 0), (2, 1)),
        (4, 3, (0, 0), (1, 0)),
        (4, 3, (0, 0), (2, 2)),
        (3, 4, (1, 1), (2, 1)),
    ] {
        println!("   {}", check_separated(w, h, first, second));
    }

    println!("2. Exact block renormalization of the layer model");
    for (cx, cy, bx, by) in [(2, 1, 2, 2), (1, 1, 3, 3), (2, 1, 3, 2), (2, 2, 3, 1), (3, 1, 2, 2), (1, 2, 3, 2)] {
        println!("   {}", check_block(cx, cy, bx, by));
    }

    println!("3. Scalar example against the native per-step cap 1/64");
    let residual = (2f64).ln() / 4.0;
    println!(
        "   note's first-step residual (log 2)/4 = {residual:.6}; cap 1/64 = {:.6}; ratio = {:.3}",
        1.0 / 64.0,
        residual * 64.0
    );
    let lambda_a = 1.0 / 8.0;
    let lambda_b = lambda_a * (-1.0f64 / 16.0).exp();
    let c_a = -0.5 * lambda_a.ln();
    let c_b = -0.5 * lambda_b.ln();
    let h0 = 0.5 * (c_a + c_b);
    println!(
        "   rescaled pair lambda = 1/8 and (1/8)exp(-1/16): residual {:.6} (= 1/64), h0 = {h0:.6}, \
         limits 4 lambda^2 = {:.6} and {:.6}, difference {:.6}",
        (c_b - h0).abs(),
        4.0 * lambda_a * lambda_a,
        4.0 * lambda_b * lambda_b,
        4.0 * (lambda_a * lambda_a - lambda_b * lambda_b)
    );

    println!("4. Threshold period for the common chart of retained supports (illustrative clocks)");
    // Condition: 10 (4 B_m + 2)(L + m) < P d_m for all m, with L = ceil(ln P), d_m = 3^m,
    // B_m = ceil((ln(bar + c ln d_m))^2). For fixed m, P / (ceil(ln P) + m) increases with P.
    for bar in [2.0f64, 10.0, 300.0] {
        for c in [0.05f64, 0.5] {
            let holds = |p: f64| -> bool {
                let big_l = p.ln().ceil();
                (0..200).all(|m| {
                    let ln_d = m as f64 * 3f64.ln();
                    let b = ((bar + c * ln_d).ln().powi(2)).ceil();
                    // compare in logarithms to avoid overflow of 3^m
                    (10.0 * (4.0 * b + 2.0) * (big_l + m as f64)).ln() < p.ln() + ln_d
                })
            };
            let mut p = 4.0;
            while !holds(p) {
                p += 4.0;
            }
            println!("   bar = {bar}, slope constant {c}: smallest period (multiple of 4) is P0 = {p}");
        }
    }
}
