// YM-R116. Exact doubling costs for Z2 gauge theory.
//
// Plaquette weight A + B sigma, with integers A > B > 0. Then both
// Boltzmann weights A+B and A-B are positive. The reduced sums below
// omit the universal factor 2^{number of links}.
//
// Two-dimensional torus, P plaquettes: the closed surfaces are the
// empty set and the full set, so the reduced sums are A^P + B^P and,
// for one twisted plaquette, A^P - B^P.
//
// Product extension: one independent copy of that torus at each
// transverse site. Spectator extension: one copy, plus free links in
// the other directions. Three-dimensional torus: closed surfaces are
// the kernel of the plaquette boundary over GF(2). The vortex reverses
// the sign on every 01-plaquette at spatial position (0,0), one per
// site of the third side. That third side is the side being doubled.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R116/z2_tables.rs
//        -o grok-desk/build/z2_tables
//   nice -n 19 grok-desk/build/z2_tables

use std::cmp::Ordering;
use std::process::exit;

#[derive(Clone)]
struct Big {
    d: Vec<u32>,
}

impl Big {
    fn zero() -> Big {
        Big { d: Vec::new() }
    }

    fn from_u64(mut x: u64) -> Big {
        let mut d = Vec::new();
        while x > 0 {
            d.push(x as u32);
            x >>= 32;
        }
        Big { d }
    }

    fn from_u128(mut x: u128) -> Big {
        let mut d = Vec::new();
        while x > 0 {
            d.push(x as u32);
            x >>= 32;
        }
        Big { d }
    }

    fn norm(&mut self) {
        while self.d.last() == Some(&0) {
            self.d.pop();
        }
    }

    fn is_zero(&self) -> bool {
        self.d.is_empty()
    }

    fn cmp_big(&self, other: &Big) -> Ordering {
        if self.d.len() != other.d.len() {
            return self.d.len().cmp(&other.d.len());
        }
        for i in (0..self.d.len()).rev() {
            if self.d[i] != other.d[i] {
                return self.d[i].cmp(&other.d[i]);
            }
        }
        Ordering::Equal
    }

    fn add(&self, other: &Big) -> Big {
        let n = self.d.len().max(other.d.len());
        let mut d = Vec::with_capacity(n + 1);
        let mut carry = 0u64;
        for i in 0..n {
            let av = if i < self.d.len() { self.d[i] as u64 } else { 0 };
            let bv = if i < other.d.len() { other.d[i] as u64 } else { 0 };
            let t = av + bv + carry;
            d.push(t as u32);
            carry = t >> 32;
        }
        if carry > 0 {
            d.push(carry as u32);
        }
        Big { d }
    }

    fn sub(&self, other: &Big) -> Big {
        assert!(self.cmp_big(other) != Ordering::Less);
        let mut d = vec![0u32; self.d.len()];
        let mut borrow = 0i64;
        for i in 0..self.d.len() {
            let av = self.d[i] as i64;
            let bv = if i < other.d.len() { other.d[i] as i64 } else { 0 };
            let mut t = av - bv - borrow;
            if t < 0 {
                t += 1i64 << 32;
                borrow = 1;
            } else {
                borrow = 0;
            }
            d[i] = t as u32;
        }
        assert_eq!(borrow, 0);
        let mut out = Big { d };
        out.norm();
        out
    }

    fn mul_u32(&self, m: u32) -> Big {
        if m == 0 || self.d.is_empty() {
            return Big::zero();
        }
        let mut d = Vec::with_capacity(self.d.len() + 1);
        let mut carry = 0u64;
        for &limb in &self.d {
            let t = limb as u64 * m as u64 + carry;
            d.push(t as u32);
            carry = t >> 32;
        }
        if carry > 0 {
            d.push(carry as u32);
        }
        Big { d }
    }

    fn mul_u64(&self, m: u64) -> Big {
        let low = self.mul_u32(m as u32);
        let high = self.mul_u32((m >> 32) as u32);
        low.add(&high.shift_limbs(1))
    }

    fn mul(&self, other: &Big) -> Big {
        if self.d.is_empty() || other.d.is_empty() {
            return Big::zero();
        }
        let mut d = vec![0u32; self.d.len() + other.d.len()];
        for (i, &a) in self.d.iter().enumerate() {
            let mut carry = 0u64;
            for (j, &b) in other.d.iter().enumerate() {
                let t = d[i + j] as u64 + a as u64 * b as u64 + carry;
                d[i + j] = t as u32;
                carry = t >> 32;
            }
            d[i + other.d.len()] = carry as u32;
        }
        let mut out = Big { d };
        out.norm();
        out
    }

    fn shift_limbs(&self, limbs: usize) -> Big {
        if self.d.is_empty() {
            return Big::zero();
        }
        let mut d = vec![0u32; limbs];
        d.extend_from_slice(&self.d);
        Big { d }
    }

    fn bitlen(&self) -> u32 {
        match self.d.last() {
            None => 0,
            Some(&hi) => (self.d.len() as u32 - 1) * 32 + (32 - hi.leading_zeros()),
        }
    }

    fn shr_u64(&self, shift: u32) -> u64 {
        let mut out = 0u64;
        for b in 0..64u32 {
            let pos = shift + b;
            let limb_index = (pos / 32) as usize;
            if limb_index >= self.d.len() {
                break;
            }
            let bit = (self.d[limb_index] >> (pos % 32)) & 1;
            out |= (bit as u64) << b;
        }
        out
    }

    fn pow_u32(base: u32, exp: usize) -> Big {
        let mut out = Big::from_u64(1);
        for _ in 0..exp {
            out = out.mul_u32(base);
        }
        out
    }
}

fn split_pow2(value: &Big) -> (f64, i32) {
    let bits = value.bitlen();
    assert!(bits > 0);
    if bits <= 53 {
        return (value.shr_u64(0) as f64, 0);
    }
    let shift = (bits - 53) as i32;
    let mant = value.shr_u64((bits - 53) as u32) as f64;
    (mant, shift)
}

fn ratio_f64(num: &Big, den: &Big) -> f64 {
    let (numerator, num_shift) = split_pow2(num);
    let (denominator, den_shift) = split_pow2(den);
    (numerator / denominator) * (2f64).powi(num_shift - den_shift)
}

fn ln_big(value: &Big) -> f64 {
    let (mant, shift) = split_pow2(value);
    mant.ln() + (shift as f64) * 2f64.ln()
}

fn ln_ratio(num: &Big, den: &Big) -> f64 {
    assert!(!num.is_zero() && !den.is_zero());
    match num.cmp_big(den) {
        Ordering::Equal => 0.0,
        ord => {
            let diff = if ord == Ordering::Greater {
                num.sub(den)
            } else {
                den.sub(num)
            };
            let rel = ratio_f64(&diff, den);
            if rel < 0.5 {
                if ord == Ordering::Greater {
                    rel.ln_1p()
                } else {
                    (-rel).ln_1p()
                }
            } else {
                ln_big(num) - ln_big(den)
            }
        }
    }
}

fn sci(value: f64) -> String {
    if value == 0.0 {
        "0".to_string()
    } else {
        format!("{:.12e}", value)
    }
}

const PLANES: [(usize, usize); 3] = [(0, 1), (0, 2), (1, 2)];

fn volume(n: [usize; 3]) -> usize {
    n[0] * n[1] * n[2]
}

fn site(n: [usize; 3], mut x: [usize; 3]) -> usize {
    for i in 0..3 {
        x[i] %= n[i];
    }
    x[0] + n[0] * (x[1] + n[1] * x[2])
}

fn link_index(n: [usize; 3], dir: usize, x: [usize; 3]) -> usize {
    dir * volume(n) + site(n, x)
}

fn plaquette_index(n: [usize; 3], plane: usize, x: [usize; 3]) -> usize {
    plane * volume(n) + site(n, x)
}

fn plaquette_links(n: [usize; 3], plane: usize, x: [usize; 3]) -> [usize; 4] {
    let (d1, d2) = PLANES[plane];
    let mut head = x;
    head[d1] += 1;
    let mut side = x;
    side[d2] += 1;
    [
        link_index(n, d1, x),
        link_index(n, d2, head),
        link_index(n, d1, side),
        link_index(n, d2, x),
    ]
}

fn cube_boundary(n: [usize; 3], x: [usize; 3]) -> u128 {
    let mut mask = 0u128;
    // Faces normal to direction 2 are 01-plaquettes.
    mask |= 1u128 << plaquette_index(n, 0, x);
    let mut shift = x;
    shift[2] += 1;
    mask |= 1u128 << plaquette_index(n, 0, shift);
    mask |= 1u128 << plaquette_index(n, 1, x);
    shift = x;
    shift[1] += 1;
    mask |= 1u128 << plaquette_index(n, 1, shift);
    mask |= 1u128 << plaquette_index(n, 2, x);
    shift = x;
    shift[0] += 1;
    mask |= 1u128 << plaquette_index(n, 2, shift);
    mask
}

fn twist_stack(n: [usize; 3]) -> u128 {
    let mut mask = 0u128;
    for x2 in 0..n[2] {
        mask |= 1u128 << plaquette_index(n, 0, [0, 0, x2]);
    }
    mask
}

fn coboundary_rows(n: [usize; 3]) -> Vec<u128> {
    let n_links = 3 * volume(n);
    let mut rows = vec![0u128; n_links];
    for plane in 0..3 {
        for x0 in 0..n[0] {
            for x1 in 0..n[1] {
                for x2 in 0..n[2] {
                    let p = plaquette_index(n, plane, [x0, x1, x2]);
                    for link in plaquette_links(n, plane, [x0, x1, x2]) {
                        rows[link] ^= 1u128 << p;
                    }
                }
            }
        }
    }
    rows
}

fn kernel_basis(original: &[u128], n_cols: usize) -> Vec<u128> {
    let mut rows = original.to_vec();
    let mut pivot_of_row: Vec<Option<usize>> = vec![None; rows.len()];
    let mut rank = 0usize;
    for col in 0..n_cols {
        let mut pivot = None;
        for r in rank..rows.len() {
            if ((rows[r] >> col) & 1) == 1 {
                pivot = Some(r);
                break;
            }
        }
        if let Some(p) = pivot {
            rows.swap(rank, p);
            for r in 0..rows.len() {
                if r != rank && ((rows[r] >> col) & 1) == 1 {
                    let mask = rows[rank];
                    rows[r] ^= mask;
                }
            }
            pivot_of_row[rank] = Some(col);
            rank += 1;
        }
    }
    let mut pivot_row = vec![None; n_cols];
    for r in 0..rank {
        if let Some(col) = pivot_of_row[r] {
            pivot_row[col] = Some(r);
        }
    }
    let mut basis = Vec::new();
    for col in 0..n_cols {
        if pivot_row[col].is_none() {
            let mut vector = 1u128 << col;
            for c in 0..n_cols {
                if let Some(r) = pivot_row[c] {
                    if ((rows[r] >> col) & 1) == 1 {
                        vector ^= 1u128 << c;
                    }
                }
            }
            basis.push(vector);
        }
    }
    basis
}

fn is_closed(rows: &[u128], surface: u128) -> bool {
    rows.iter().all(|row| (row & surface).count_ones() % 2 == 0)
}

struct SurfaceCount {
    even: Vec<u64>,
    odd: Vec<u64>,
    dim: usize,
    coboundary_odd: u64,
}

fn count_surfaces(n: [usize; 3]) -> SurfaceCount {
    let vol = volume(n);
    let n_plaq = 3 * vol;
    assert!(n_plaq < 128);
    let rows = coboundary_rows(n);
    let basis = kernel_basis(&rows, n_plaq);
    for &vector in &basis {
        assert!(is_closed(&rows, vector));
    }
    if n[0] > 1 && n[1] > 1 && n[2] > 1 {
        let cube = cube_boundary(n, [0, 0, 0]);
        assert!(is_closed(&rows, cube));
    }
    let twist = twist_stack(n);
    assert_eq!(twist.count_ones() as usize, n[2]);
    // The coboundary of one link pairs evenly with every closed surface.
    let coboundary = rows[0];
    let dim = basis.len();
    assert!(dim <= 26, "dim {} is past the enumeration bound", dim);
    let mut even = vec![0u64; n_plaq + 1];
    let mut odd = vec![0u64; n_plaq + 1];
    let mut coboundary_odd = 0u64;
    let mut surface = 0u128;
    let total = 1u64 << dim;
    for step in 0..total {
        if step > 0 {
            let bit = step.trailing_zeros() as usize;
            surface ^= basis[bit];
        }
        let area = surface.count_ones() as usize;
        if (surface & twist).count_ones() % 2 == 0 {
            even[area] += 1;
        } else {
            odd[area] += 1;
        }
        if (surface & coboundary).count_ones() % 2 == 1 {
            coboundary_odd += 1;
        }
    }
    SurfaceCount {
        even,
        odd,
        dim,
        coboundary_odd,
    }
}

fn eval_sums(count: &SurfaceCount, big_a: u32, big_b: u32) -> (Big, Big) {
    let p = count.even.len() - 1;
    let mut even_sum = Big::zero();
    let mut odd_sum = Big::zero();
    let mut a_pow = Big::pow_u32(big_a, p);
    let mut b_pow = Big::from_u64(1);
    for k in 0..=p {
        let term = a_pow.mul(&b_pow);
        even_sum = even_sum.add(&term.mul_u64(count.even[k]));
        odd_sum = odd_sum.add(&term.mul_u64(count.odd[k]));
        if k != p {
            a_pow = Big::pow_u32(big_a, p - k - 1);
            b_pow = b_pow.mul_u32(big_b);
        }
    }
    let total = even_sum.add(&odd_sum);
    let twisted = if even_sum.cmp_big(&odd_sum) == Ordering::Greater {
        even_sum.sub(&odd_sum)
    } else {
        Big::zero()
    };
    (total, twisted)
}

fn brute_3d(n: [usize; 3], big_a: u32, big_b: u32, twisted: bool) -> u128 {
    let n_links = 3 * volume(n);
    assert!(n_links <= 24);
    let plus = (big_a + big_b) as u128;
    let minus = (big_a - big_b) as u128;
    let mut plaquettes = Vec::new();
    for plane in 0..3 {
        for x0 in 0..n[0] {
            for x1 in 0..n[1] {
                for x2 in 0..n[2] {
                    let links = plaquette_links(n, plane, [x0, x1, x2]);
                    let flip = twisted && plane == 0 && x0 == 0 && x1 == 0;
                    plaquettes.push((links, flip));
                }
            }
        }
    }
    let mut total = 0u128;
    let last = 1u32 << n_links;
    for mask in 0..last {
        let mut weight = 1u128;
        for &(links, flip) in &plaquettes {
            let mut negatives = 0u32;
            for link in links {
                negatives ^= (mask >> link) & 1;
            }
            let sigma_plus = negatives == 0;
            let favorable = sigma_plus ^ flip;
            weight = weight.checked_mul(if favorable { plus } else { minus }).unwrap();
        }
        total = total.checked_add(weight).unwrap();
    }
    total
}

fn brute_2d(n0: usize, n1: usize, big_a: u32, big_b: u32, twisted: bool) -> u128 {
    let p = n0 * n1;
    let n_links = 2 * p;
    assert!(n_links <= 16);
    let plus = (big_a + big_b) as u128;
    let minus = (big_a - big_b) as u128;
    let mut plaquettes = Vec::new();
    for x0 in 0..n0 {
        for x1 in 0..n1 {
            let l0 = x0 + n0 * x1;
            let l1 = p + ((x0 + 1) % n0) + n0 * x1;
            let l2 = x0 + n0 * ((x1 + 1) % n1);
            let l3 = p + x0 + n0 * x1;
            // dir 0 links occupy 0..p, dir 1 links occupy p..2p.
            let _ = l0;
            let links = [l0, l1, l2, l3];
            let flip = twisted && x0 == 0 && x1 == 0;
            plaquettes.push((links, flip));
        }
    }
    let mut total = 0u128;
    for mask in 0..(1u32 << n_links) {
        let mut weight = 1u128;
        for &(links, flip) in &plaquettes {
            let mut negatives = 0u32;
            for link in links {
                negatives ^= (mask >> link) & 1;
            }
            let favorable = (negatives == 0) ^ flip;
            weight = weight.checked_mul(if favorable { plus } else { minus }).unwrap();
        }
        total = total.checked_add(weight).unwrap();
    }
    total
}

fn spatial_bit(n0: usize, n1: usize, dir: usize, x0: usize, x1: usize) -> usize {
    dir * n0 * n1 + (x0 % n0) + n0 * (x1 % n1)
}

fn transfer_trace(n0: usize, n1: usize, n2: usize, big_a: u32, big_b: u32, twist: bool) -> Big {
    assert_eq!((n0, n1), (2, 2));
    let sites = n0 * n1;
    let n_state = 1usize << (2 * sites);
    let n_tau = 1usize << sites;
    let plus = (big_a + big_b) as u128;
    let minus = (big_a - big_b) as u128;
    let mut spatial = vec![0u128; n_state];
    for state in 0..n_state {
        let mut weight = 1u128;
        for x0 in 0..n0 {
            for x1 in 0..n1 {
                let links = [
                    spatial_bit(n0, n1, 0, x0, x1),
                    spatial_bit(n0, n1, 1, x0 + 1, x1),
                    spatial_bit(n0, n1, 0, x0, x1 + 1),
                    spatial_bit(n0, n1, 1, x0, x1),
                ];
                let mut negatives = 0u32;
                for link in links {
                    negatives ^= ((state >> link) & 1) as u32;
                }
                let flip = twist && x0 == 0 && x1 == 0;
                let favorable = (negatives == 0) ^ flip;
                weight *= if favorable { plus } else { minus };
            }
        }
        spatial[state] = weight;
    }
    let mut matrix = vec![0u128; n_state * n_state];
    for state in 0..n_state {
        for next in 0..n_state {
            let mut sum = 0u128;
            for tau in 0..n_tau {
                let mut weight = 1u128;
                for dir in 0..2 {
                    for x0 in 0..n0 {
                        for x1 in 0..n1 {
                            let bit = spatial_bit(n0, n1, dir, x0, x1);
                            let head0 = (x0 + if dir == 0 { 1 } else { 0 }) % n0;
                            let head1 = (x1 + if dir == 1 { 1 } else { 0 }) % n1;
                            let tail = x0 + n0 * x1;
                            let head = head0 + n0 * head1;
                            let mut negatives = 0u32;
                            negatives ^= ((state >> bit) & 1) as u32;
                            negatives ^= ((next >> bit) & 1) as u32;
                            negatives ^= ((tau >> tail) & 1) as u32;
                            negatives ^= ((tau >> head) & 1) as u32;
                            weight *= if negatives == 0 { plus } else { minus };
                        }
                    }
                }
                sum += weight;
            }
            matrix[state * n_state + next] = spatial[state] * sum;
        }
    }
    if n2 == 1 {
        let mut trace = Big::zero();
        for i in 0..n_state {
            trace = trace.add(&Big::from_u128(matrix[i * n_state + i]));
        }
        return trace;
    }
    let mut square = vec![0u128; n_state * n_state];
    for i in 0..n_state {
        for k in 0..n_state {
            let aik = matrix[i * n_state + k];
            if aik == 0 {
                continue;
            }
            for j in 0..n_state {
                let prod = aik.checked_mul(matrix[k * n_state + j]).unwrap();
                square[i * n_state + j] = square[i * n_state + j].checked_add(prod).unwrap();
            }
        }
    }
    if n2 == 2 {
        let mut trace = Big::zero();
        for i in 0..n_state {
            trace = trace.add(&Big::from_u128(square[i * n_state + i]));
        }
        return trace;
    }
    if n2 == 3 {
        // Tr(T^3) = sum_{i,j} T_{ij} (T^2)_{ji}.
        let mut trace = Big::zero();
        for i in 0..n_state {
            for j in 0..n_state {
                let prod = Big::from_u128(matrix[i * n_state + j])
                    .mul(&Big::from_u128(square[j * n_state + i]));
                trace = trace.add(&prod);
            }
        }
        return trace;
    }
    if n2 == 4 {
        let mut trace = Big::zero();
        for i in 0..n_state {
            for j in 0..n_state {
                let prod = Big::from_u128(square[i * n_state + j])
                    .mul(&Big::from_u128(square[j * n_state + i]));
                trace = trace.add(&prod);
            }
        }
        return trace;
    }
    if n2 == 6 {
        // S = T^2 fits in u128. Tr(T^6) = Tr(S^3) = sum_{i,j,k} S_{ij} S_{jk} S_{ki}.
        let mut trace = Big::zero();
        for i in 0..n_state {
            for k in 0..n_state {
                let sik = Big::from_u128(square[i * n_state + k]);
                if sik.is_zero() {
                    continue;
                }
                for j in 0..n_state {
                    let prod = sik
                        .mul(&Big::from_u128(square[k * n_state + j]))
                        .mul(&Big::from_u128(square[j * n_state + i]));
                    trace = trace.add(&prod);
                }
            }
        }
        return trace;
    }
    panic!("transfer trace is coded for sides 1, 2, 3, 4, and 6");
}

struct Pair {
    n: usize,
    doubled: usize,
    plain: Big,
    vortex: Big,
    plain_double: Big,
    vortex_double: Big,
}

fn print_pair(model: &str, detail: &str, pair: &Pair, failures: &mut u32) {
    let delta = ln_ratio(&pair.plain, &pair.vortex);
    let delta2 = ln_ratio(&pair.plain_double, &pair.vortex_double);
    let p = ln_ratio(&pair.plain.mul(&pair.plain), &pair.plain_double);
    let pv = ln_ratio(&pair.vortex.mul(&pair.vortex), &pair.vortex_double);
    let gap = pv - p;
    let from_delta = delta2 - 2.0 * delta;
    let residual = from_delta - gap;
    let p_zero = pair.plain.mul(&pair.plain).cmp_big(&pair.plain_double) == Ordering::Equal;
    let pv_zero = pair.vortex.mul(&pair.vortex).cmp_big(&pair.vortex_double) == Ordering::Equal;
    let left = pair.vortex.mul(&pair.vortex).mul(&pair.plain_double);
    let right = pair.plain.mul(&pair.plain).mul(&pair.vortex_double);
    let gap_ord = left.cmp_big(&right);
    let gap_zero = gap_ord == Ordering::Equal;
    let ratio = if gap_zero {
        0.0
    } else if delta == 0.0 {
        f64::NAN
    } else {
        gap / delta
    };
    let denom = p + pv;
    let triple = if gap_zero {
        0.0
    } else if denom == 0.0 {
        f64::NAN
    } else {
        gap.abs() / (delta.abs() * denom)
    };
    let ok = residual.abs() < 1e-8 && !ratio.is_nan();
    if !ok {
        *failures += 1;
    }
    println!(
        "ROW {} {} n={} N={} delta={} p={} pv={} Delta={} Delta/delta={} |Delta|/(delta(p+pv))={} p_zero={} pv_zero={} Delta_sign={} residual={} {}",
        model,
        detail,
        pair.n,
        pair.doubled,
        sci(delta),
        sci(p),
        sci(pv),
        sci(gap),
        sci(ratio),
        sci(triple),
        if p_zero { "yes" } else { "no" },
        if pv_zero { "yes" } else { "no" },
        match gap_ord {
            Ordering::Less => "negative",
            Ordering::Equal => "zero",
            Ordering::Greater => "positive",
        },
        sci(residual),
        if ok { "ok" } else { "FAIL" }
    );
}

fn mark(failures: &mut u32, name: &str, ok: bool) {
    println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
    if !ok {
        *failures += 1;
    }
}

fn main() {
    let mut failures = 0u32;

    println!("definitions:");
    println!("weight per plaquette = A + B*sigma, A > B > 0");
    println!("reduced sum omits 2^(number of links)");
    println!("2d closed form: A^P + B^P, and A^P - B^P with one twist");
    println!("product: Z = z^(ell3*ell4), independent 2d copies");
    println!("spectator: Z = z * 2^(2*x1*x2*ell3*ell4), one 2d copy and free links");
    println!("3d vortex: sign flip on every 01-plaquette at (0,0,x2)");

    // Logarithms.
    let ten20 = Big::pow_u32(10, 20);
    let log_gap = (ln_big(&ten20) - 20.0 * 10f64.ln()).abs();
    mark(&mut failures, "ln(10^20) = 20 ln 10", log_gap < 1e-9);
    let ratio_gap = (ln_ratio(&Big::from_u64(1_000_000_001), &Big::from_u64(1_000_000_000))
        - (1e-9f64).ln_1p())
    .abs();
    mark(&mut failures, "ln(1+1e-9) through the close branch", ratio_gap < 1e-15);
    let moderate = (ln_ratio(&Big::from_u64(82), &Big::from_u64(80)) - (82.0f64 / 80.0).ln()).abs();
    mark(&mut failures, "ln(82/80)", moderate < 1e-12);

    // Kernel self-test: x0 + x1 = 0 in three variables.
    let basis = kernel_basis(&[0b011u128], 3);
    mark(&mut failures, "kernel dimension of one relation is 2", basis.len() == 2);
    mark(&mut failures, 
        "kernel contains (1,1,0)",
        basis.contains(&0b011u128),
    );
    mark(&mut failures, "kernel contains (0,0,1)", basis.contains(&0b100u128));

    // Two-dimensional closed form against enumeration.
    for &(n0, n1) in &[(1usize, 1usize), (2, 2), (3, 2)] {
        let p = n0 * n1;
        for &(big_a, big_b) in &[(2u32, 1u32), (5, 4)] {
            let links = 2 * p;
            let plain = brute_2d(n0, n1, big_a, big_b, false);
            let vortex = brute_2d(n0, n1, big_a, big_b, true);
            let expect = Big::pow_u32(big_a, p).add(&Big::pow_u32(big_b, p));
            let expect_v = Big::pow_u32(big_a, p).sub(&Big::pow_u32(big_b, p));
            let scale = Big::from_u64(1u64 << links);
            let got = scale.mul(&expect);
            let got_v = scale.mul(&expect_v);
            mark(&mut failures, 
                &format!("2d {}x{} A={} B={} untwisted", n0, n1, big_a, big_b),
                got.cmp_big(&Big::from_u128(plain)) == Ordering::Equal,
            );
            mark(&mut failures, 
                &format!("2d {}x{} A={} B={} twisted", n0, n1, big_a, big_b),
                got_v.cmp_big(&Big::from_u128(vortex)) == Ordering::Equal,
            );
        }
    }

    // Product and spectator rows. The reduced 2d sums already carry the ratio.
    println!("-- product and spectator --");
    let couplings = [(2u32, 1u32), (3, 1), (5, 1), (5, 4)];
    for &(n0, n1) in &[(2usize, 2usize), (3, 2)] {
        let p = n0 * n1;
        for &(big_a, big_b) in &couplings {
            let z = Big::pow_u32(big_a, p).add(&Big::pow_u32(big_b, p));
            let zv = Big::pow_u32(big_a, p).sub(&Big::pow_u32(big_b, p));
            mark(&mut failures, 
                &format!("2d reduced vortex is positive {}x{} A={} B={}", n0, n1, big_a, big_b),
                zv.cmp_big(&Big::zero()) == Ordering::Greater
                    && z.cmp_big(&zv) == Ordering::Greater,
            );
            for &ell4 in &[1usize, 2] {
                let layer = pow_big(&z, ell4);
                let layer_v = pow_big(&zv, ell4);
                for &ell in &[1usize, 2] {
                    let doubled = ell * 2;
                    let pair = Pair {
                        n: ell,
                        doubled,
                        plain: pow_big(&layer, ell),
                        vortex: pow_big(&layer_v, ell),
                        plain_double: pow_big(&layer, doubled),
                        vortex_double: pow_big(&layer_v, doubled),
                    };
                    // Exact vanishing: a pure exponential has S(ell)^2 = S(2 ell)
                    // only after the layer base is absorbed. pow(layer, ell)^2
                    // equals pow(layer, 2 ell).
                    let plain_zero = pair.plain.mul(&pair.plain).cmp_big(&pair.plain_double)
                        == Ordering::Equal;
                    let vortex_zero = pair.vortex.mul(&pair.vortex).cmp_big(&pair.vortex_double)
                        == Ordering::Equal;
                    mark(&mut failures, 
                        &format!(
                            "product pure exponential {}x{} ell4={} ell={} A={} B={}",
                            n0, n1, ell4, ell, big_a, big_b
                        ),
                        plain_zero && vortex_zero,
                    );
                    print_pair(
                        "product",
                        &format!("plane={}x{} ell4={} A={} B={}", n0, n1, ell4, big_a, big_b),
                        &pair,
                        &mut failures,
                    );
                }
                // Spectator: the free-link factor is common and cancels in every
                // ratio, so the reduced sums are the 2d sums, independent of ell.
                let pair = Pair {
                    n: 1,
                    doubled: 2,
                    plain: z.clone(),
                    vortex: zv.clone(),
                    plain_double: z.clone(),
                    vortex_double: zv.clone(),
                };
                print_pair(
                    "spectator",
                    &format!("plane={}x{} A={} B={}", n0, n1, big_a, big_b),
                    &pair,
                    &mut failures,
                );
                let delta = ln_ratio(&z, &zv);
                let gap = ln_ratio(&zv.mul(&zv), &zv) - ln_ratio(&z.mul(&z), &z);
                mark(&mut failures, 
                    &format!(
                        "spectator Delta = -delta {}x{} A={} B={}",
                        n0, n1, big_a, big_b
                    ),
                    (gap + delta).abs() < 1e-9,
                );
            }
        }
    }

    // Three-dimensional surface counts, then the doubling rows.
    println!("-- three-dimensional enumeration --");
    let mut geometries: Vec<([usize; 3], SurfaceCount)> = Vec::new();
    let shapes = [
        [2usize, 2, 1],
        [2, 2, 2],
        [2, 2, 3],
        [2, 2, 4],
        [2, 2, 6],
        [2, 3, 2],
        [2, 3, 4],
    ];
    for shape in shapes {
        let count = count_surfaces(shape);
        let vol = volume(shape);
        println!(
            "GEOMETRY {}x{}x{} dim={} expected={} coboundary_odd={} surfaces={}",
            shape[0],
            shape[1],
            shape[2],
            count.dim,
            vol + 2,
            count.coboundary_odd,
            (count.even.iter().sum::<u64>()) + count.odd.iter().sum::<u64>()
        );
        mark(&mut failures, 
            &format!("dim = volume + 2 for {}x{}x{}", shape[0], shape[1], shape[2]),
            count.dim == vol + 2,
        );
        mark(&mut failures, 
            &format!("link coboundary pairs evenly {}x{}x{}", shape[0], shape[1], shape[2]),
            count.coboundary_odd == 0,
        );
        let surfaces = 1u64 << count.dim;
        let enumerated = count.even.iter().sum::<u64>() + count.odd.iter().sum::<u64>();
        mark(&mut failures, 
            &format!("Gray code covers the kernel {}x{}x{}", shape[0], shape[1], shape[2]),
            enumerated == surfaces,
        );
        geometries.push((shape, count));
    }

    println!("-- configuration sum against the surface sum --");
    for &(big_a, big_b) in &[(2u32, 1u32), (5, 4)] {
        for &shape in &[[2usize, 2, 1], [2, 2, 2]] {
            let count = geometries
                .iter()
                .find(|(s, _)| *s == shape)
                .map(|(_, c)| c)
                .unwrap();
            let (plain, vortex) = eval_sums(count, big_a, big_b);
            let scale = Big::from_u64(1u64 << (3 * volume(shape)));
            let brute_plain = Big::from_u128(brute_3d(shape, big_a, big_b, false));
            let brute_vortex = Big::from_u128(brute_3d(shape, big_a, big_b, true));
            mark(&mut failures, 
                &format!("brute plain {}x{}x{} A={} B={}", shape[0], shape[1], shape[2], big_a, big_b),
                scale.mul(&plain).cmp_big(&brute_plain) == Ordering::Equal,
            );
            mark(&mut failures, 
                &format!("brute vortex {}x{}x{} A={} B={}", shape[0], shape[1], shape[2], big_a, big_b),
                scale.mul(&vortex).cmp_big(&brute_vortex) == Ordering::Equal,
            );
        }
    }

    println!("-- transfer trace against the surface sum on 2x2 x n --");
    for &(big_a, big_b) in &couplings {
        for &n2 in &[1usize, 2, 3, 4, 6] {
            let shape = [2usize, 2, n2];
            let count = geometries
                .iter()
                .find(|(s, _)| *s == shape)
                .map(|(_, c)| c)
                .unwrap();
            let (plain, vortex) = eval_sums(count, big_a, big_b);
            let scale = Big::pow_u32(2, 3 * volume(shape));
            let trace_plain = transfer_trace(2, 2, n2, big_a, big_b, false);
            let trace_vortex = transfer_trace(2, 2, n2, big_a, big_b, true);
            mark(&mut failures, 
                &format!("transfer plain 2x2x{} A={} B={}", n2, big_a, big_b),
                trace_plain.cmp_big(&scale.mul(&plain)) == Ordering::Equal,
            );
            mark(&mut failures, 
                &format!("transfer vortex 2x2x{} A={} B={}", n2, big_a, big_b),
                trace_vortex.cmp_big(&scale.mul(&vortex)) == Ordering::Equal,
            );
        }
    }

    println!("-- three-dimensional doubling rows --");
    let mut evaluated: Vec<([usize; 3], u32, u32, Big, Big)> = Vec::new();
    for &(shape, ref count) in &geometries {
        for &(big_a, big_b) in &couplings {
            let (plain, vortex) = eval_sums(count, big_a, big_b);
            mark(&mut failures, 
                &format!(
                    "positive sums {}x{}x{} A={} B={}",
                    shape[0], shape[1], shape[2], big_a, big_b
                ),
                plain.cmp_big(&vortex) == Ordering::Greater
                    && vortex.cmp_big(&Big::zero()) == Ordering::Greater,
            );
            evaluated.push((shape, big_a, big_b, plain, vortex));
        }
    }
    let pairs = [
        ([2usize, 2, 1], [2usize, 2, 2]),
        ([2, 2, 2], [2, 2, 4]),
        ([2, 2, 3], [2, 2, 6]),
        ([2, 3, 2], [2, 3, 4]),
    ];
    for &(small, large) in &pairs {
        for &(big_a, big_b) in &couplings {
            let left = evaluated
                .iter()
                .find(|(s, a, b, _, _)| *s == small && *a == big_a && *b == big_b)
                .unwrap();
            let right = evaluated
                .iter()
                .find(|(s, a, b, _, _)| *s == large && *a == big_a && *b == big_b)
                .unwrap();
            let pair = Pair {
                n: small[2],
                doubled: large[2],
                plain: left.3.clone(),
                vortex: left.4.clone(),
                plain_double: right.3.clone(),
                vortex_double: right.4.clone(),
            };
            print_pair(
                "3d",
                &format!("L1={} L2={} A={} B={}", small[0], small[1], big_a, big_b),
                &pair,
                &mut failures,
            );
        }
    }

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
        exit(1);
    }
}

fn pow_big(base: &Big, exp: usize) -> Big {
    let mut out = Big::from_u64(1);
    for _ in 0..exp {
        out = out.mul(base);
    }
    out
}
