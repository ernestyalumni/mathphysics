// YM-R116. A second evaluation of the 2x3 Z2 sums.
//
// The plaquette weight is A + B sigma, with integers A > B > 0.
// The transfer matrix in the third direction, on a spatial slice
// n0 x n1, acts on the 2^{2 n0 n1} configurations of the spatial
// links. Its entries are
//
//   T(s, s') = W(s) * Gamma(s XOR s'),
//
// where W(s) is the product of the 01-plaquette weights on that
// slice and Gamma(mask) is the sum, over the temporal links between
// two slices, of the product of the temporal-plaquette weights. The
// temporal product depends on the two spatial configurations only
// through their bitwise difference. A vortex flips the sign of B on
// the single 01-plaquette at spatial position (0, 0), on every slice,
// and therefore sits in W, not in Gamma.
//
// Tr(T^2) and Tr(T^4) are evaluated from W and Gamma by the group
// convolution on (Z/2)^{2 n0 n1}, using the Walsh transform. On every
// 2x2 coupling below, the same two traces are also evaluated by a
// direct sum over states. The 2x3 traces are compared with the
// surface enumeration. The full partition function is 2^{3 n0 n1 n2}
// times the reduced surface sum.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R116/z2_transfer.rs
//        -o grok-desk/build/z2_transfer
//   nice -n 19 grok-desk/build/z2_transfer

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

    fn from_u128(x: u128) -> Big {
        let low = Big::from_u64(x as u64);
        let high = Big::from_u64((x >> 64) as u64).shift_limbs(2);
        low.add(&high)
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

    fn norm(&mut self) {
        while self.d.last() == Some(&0) {
            self.d.pop();
        }
    }

    fn shift_limbs(&self, limbs: usize) -> Big {
        if self.d.is_empty() {
            return Big::zero();
        }
        let mut d = vec![0u32; limbs];
        d.extend_from_slice(&self.d);
        Big { d }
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

    fn pow_u32(base: u32, exp: usize) -> Big {
        let mut out = Big::from_u64(1);
        for _ in 0..exp {
            out = out.mul_u32(base);
        }
        out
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

    fn shr_bits(&self, bits: usize) -> Big {
        if bits == 0 || self.d.is_empty() {
            return self.clone();
        }
        let limb = bits / 32;
        let b = bits % 32;
        if limb >= self.d.len() {
            return Big::zero();
        }
        let mut d = Vec::new();
        if b == 0 {
            d.extend_from_slice(&self.d[limb..]);
        } else {
            for i in limb..self.d.len() {
                let mut v = self.d[i] >> b;
                if i + 1 < self.d.len() {
                    v |= self.d[i + 1] << (32 - b);
                }
                d.push(v);
            }
        }
        let mut out = Big { d };
        out.norm();
        out
    }

    fn low_bits_clear(&self, bits: usize) -> bool {
        if bits == 0 {
            return true;
        }
        let limb = bits / 32;
        let b = bits % 32;
        for i in 0..limb {
            if i < self.d.len() && self.d[i] != 0 {
                return false;
            }
        }
        if b == 0 {
            return true;
        }
        if limb >= self.d.len() {
            return true;
        }
        self.d[limb] & ((1u32 << b) - 1) == 0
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

// Signed 192-bit integer. The Walsh intermediates on a 2x3 slice fit.
#[derive(Clone, Copy)]
struct W3 {
    d: [u64; 3],
}

impl W3 {
    fn zero() -> W3 {
        W3 { d: [0; 3] }
    }

    fn from_u64(x: u64) -> W3 {
        W3 { d: [x, 0, 0] }
    }

    fn from_u128(x: u128) -> W3 {
        W3 {
            d: [x as u64, (x >> 64) as u64, 0],
        }
    }

    fn is_neg(self) -> bool {
        self.d[2] >> 63 == 1
    }

    fn add(self, other: W3) -> W3 {
        let mut d = [0u64; 3];
        let mut carry = 0u128;
        for i in 0..3 {
            carry += self.d[i] as u128 + other.d[i] as u128;
            d[i] = carry as u64;
            carry >>= 64;
        }
        W3 { d }
    }

    fn neg(self) -> W3 {
        let mut d = [0u64; 3];
        let mut carry = 1u128;
        for i in 0..3 {
            carry += (!self.d[i]) as u128;
            d[i] = carry as u64;
            carry >>= 64;
        }
        W3 { d }
    }

    fn sub(self, other: W3) -> W3 {
        self.add(other.neg())
    }

    fn mul_i64(self, m: i64) -> W3 {
        if m < 0 {
            self.mul_u64((-m) as u64).neg()
        } else {
            self.mul_u64(m as u64)
        }
    }

    fn mul_u64(self, m: u64) -> W3 {
        if self.is_neg() {
            return self.neg().mul_u64_pos(m).neg();
        }
        self.mul_u64_pos(m)
    }

    fn mul_u64_pos(self, m: u64) -> W3 {
        let mut d = [0u64; 3];
        let mut carry = 0u128;
        for i in 0..3 {
            carry += (self.d[i] as u128) * (m as u128);
            d[i] = carry as u64;
            carry >>= 64;
        }
        assert_eq!(carry, 0, "W3 multiply overflow");
        W3 { d }
    }

    fn divisible_by_pow2(self, bits: u32) -> bool {
        assert!(bits < 64);
        if bits == 0 {
            return true;
        }
        let mask = (1u64 << bits) - 1;
        self.d[0] & mask == 0
    }

    fn shr(self, bits: u32) -> W3 {
        assert!(bits < 64);
        assert!(self.divisible_by_pow2(bits));
        if self.is_neg() {
            return self.neg().shr_pos(bits).neg();
        }
        self.shr_pos(bits)
    }

    fn shr_pos(self, bits: u32) -> W3 {
        let mut out = [0u64; 3];
        for i in 0..3 {
            let mut v = self.d[i] >> bits;
            if bits > 0 && i + 1 < 3 {
                v |= self.d[i + 1] << (64 - bits);
            }
            out[i] = v;
        }
        W3 { d: out }
    }

    fn low_i64(self) -> i64 {
        if self.is_neg() {
            let p = self.neg();
            assert_eq!(p.d[1], 0);
            assert_eq!(p.d[2], 0);
            assert!(p.d[0] <= i64::MAX as u64);
            -(p.d[0] as i64)
        } else {
            assert_eq!(self.d[1], 0);
            assert_eq!(self.d[2], 0);
            assert!(self.d[0] <= i64::MAX as u64);
            self.d[0] as i64
        }
    }

    fn low_u128(self) -> u128 {
        assert!(!self.is_neg());
        assert_eq!(self.d[2], 0, "value does not fit in u128");
        (self.d[0] as u128) | ((self.d[1] as u128) << 64)
    }
}

// Unsigned 384-bit accumulator for a full partition function.
#[derive(Clone, Copy)]
struct W6 {
    d: [u64; 6],
}

impl W6 {
    fn zero() -> W6 {
        W6 { d: [0; 6] }
    }

    fn add(self, other: W6) -> W6 {
        let mut d = [0u64; 6];
        let mut carry = 0u128;
        for i in 0..6 {
            carry += self.d[i] as u128 + other.d[i] as u128;
            d[i] = carry as u64;
            carry >>= 64;
        }
        assert_eq!(carry, 0, "W6 add overflow");
        W6 { d }
    }

    fn to_big(self) -> Big {
        let mut out = Big::zero();
        for (i, &limb) in self.d.iter().enumerate() {
            let part = Big::from_u64(limb).shift_limbs(2 * i);
            out = out.add(&part);
        }
        out
    }
}

fn mul_u128(a: u128, b: u128) -> [u64; 4] {
    let a0 = a as u64;
    let a1 = (a >> 64) as u64;
    let b0 = b as u64;
    let b1 = (b >> 64) as u64;
    let p00 = (a0 as u128) * (b0 as u128);
    let p01 = (a0 as u128) * (b1 as u128);
    let p10 = (a1 as u128) * (b0 as u128);
    let p11 = (a1 as u128) * (b1 as u128);
    let d0 = p00 as u64;
    let mut carry = (p00 >> 64) + (p01 & 0xffff_ffff_ffff_ffff) + (p10 & 0xffff_ffff_ffff_ffff);
    let d1 = carry as u64;
    carry >>= 64;
    carry += (p01 >> 64) + (p10 >> 64) + (p11 & 0xffff_ffff_ffff_ffff);
    let d2 = carry as u64;
    carry >>= 64;
    carry += p11 >> 64;
    let d3 = carry as u64;
    assert_eq!(carry >> 64, 0);
    [d0, d1, d2, d3]
}

fn term(k: u128, w1: u64, w2: u64) -> W6 {
    let square = mul_u128(k, k);
    let mut d = [0u64; 6];
    let mut carry = 0u128;
    for i in 0..4 {
        carry += (square[i] as u128) * (w1 as u128);
        d[i] = carry as u64;
        carry >>= 64;
    }
    d[4] = carry as u64;
    assert_eq!(carry >> 64, 0);
    carry = 0;
    let mut out = [0u64; 6];
    for i in 0..5 {
        carry += (d[i] as u128) * (w2 as u128);
        out[i] = carry as u64;
        carry >>= 64;
    }
    out[5] = carry as u64;
    assert_eq!(carry >> 64, 0);
    W6 { d: out }
}

fn walsh(a: &mut [W3]) {
    let n = a.len();
    let mut h = 1usize;
    while h < n {
        let mut i = 0usize;
        while i < n {
            for j in i..i + h {
                let u = a[j];
                let v = a[j + h];
                a[j] = u.add(v);
                a[j + h] = u.sub(v);
            }
            i += h * 2;
        }
        h *= 2;
    }
}

fn spatial_bit(n0: usize, n1: usize, dir: usize, x0: usize, x1: usize) -> usize {
    dir * n0 * n1 + (x0 % n0) + n0 * (x1 % n1)
}

fn build_weights(n0: usize, n1: usize, big_a: u64, big_b: u64, twist: bool) -> (Vec<u64>, Vec<u64>) {
    assert!(big_a > big_b && big_b > 0);
    let sites = n0 * n1;
    let n_state = 1usize << (2 * sites);
    let n_tau = 1usize << sites;
    let plus = big_a + big_b;
    let minus = big_a - big_b;
    let mut spatial = vec![0u64; n_state];
    for state in 0..n_state {
        let mut weight = 1u64;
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
                weight = weight
                    .checked_mul(if favorable { plus } else { minus })
                    .expect("spatial weight");
            }
        }
        spatial[state] = weight;
    }
    let mut gamma = vec![0u64; n_state];
    for mask in 0..n_state {
        let mut sum = 0u64;
        for tau in 0..n_tau {
            let mut weight = 1u64;
            for dir in 0..2 {
                for x0 in 0..n0 {
                    for x1 in 0..n1 {
                        let bit = spatial_bit(n0, n1, dir, x0, x1);
                        let head0 = (x0 + if dir == 0 { 1 } else { 0 }) % n0;
                        let head1 = (x1 + if dir == 1 { 1 } else { 0 }) % n1;
                        let tail = x0 + n0 * x1;
                        let head = head0 + n0 * head1;
                        let mut negatives = ((mask >> bit) & 1) as u32;
                        negatives ^= ((tau >> tail) & 1) as u32;
                        negatives ^= ((tau >> head) & 1) as u32;
                        weight = weight
                            .checked_mul(if negatives == 0 { plus } else { minus })
                            .expect("temporal weight");
                    }
                }
            }
            sum = sum.checked_add(weight).expect("gamma");
        }
        gamma[mask] = sum;
    }
    (spatial, gamma)
}

fn direct_tr2(w: &[u64], g: &[u64]) -> W6 {
    let n = w.len();
    let mut total = W6::zero();
    for s in 0..n {
        for m in 0..n {
            let gg = (g[m] as u128) * (g[m] as u128);
            let ww = (w[s] as u128) * (w[s ^ m] as u128);
            total = total.add(product_u128(gg, ww));
        }
    }
    total
}

fn direct_tr4(w: &[u64], g: &[u64]) -> W6 {
    let n = w.len();
    let mut total = W6::zero();
    for a in 0..n {
        for c in 0..n {
            let mut sum = 0u128;
            for b in 0..n {
                let gg = (g[a ^ b] as u128) * (g[b ^ c] as u128);
                sum = sum.checked_add((w[b] as u128) * gg).expect("direct K");
            }
            total = total.add(term(sum, w[a], w[c]));
        }
    }
    total
}

fn hat_w(w: &[u64]) -> Vec<i64> {
    let mut fw: Vec<W3> = w.iter().copied().map(W3::from_u64).collect();
    walsh(&mut fw);
    fw.iter().map(|v| v.low_i64()).collect()
}

fn conv_tr2(w: &[u64], g: &[u64], hw: &[i64]) -> W6 {
    let n = w.len();
    let shift = n.trailing_zeros();
    // Autocorrelation of W is the inverse Walsh transform of (hat W)^2.
    let mut point = vec![W3::zero(); n];
    for k in 0..n {
        let hat = if hw[k] >= 0 {
            W3::from_u64(hw[k] as u64)
        } else {
            W3::from_u64((-hw[k]) as u64).neg()
        };
        point[k] = hat.mul_i64(hw[k]);
    }
    walsh(&mut point);
    let mut total = W6::zero();
    for m in 0..n {
        let auto = point[m].shr(shift).low_u128();
        let gg = (g[m] as u128) * (g[m] as u128);
        // term() squares its first argument. Here the factors are auto and gg,
        // not a square of one of them, so add the product directly.
        total = total.add(product_u128(auto, gg));
    }
    total
}

fn product_u128(a: u128, b: u128) -> W6 {
    let limbs = mul_u128(a, b);
    W6 {
        d: [limbs[0], limbs[1], limbs[2], limbs[3], 0, 0],
    }
}

fn conv_tr4(w: &[u64], g: &[u64], hw: &[i64]) -> W6 {
    let n = w.len();
    let shift = n.trailing_zeros();
    let mut total = W6::zero();
    for delta in 0..n {
        let mut f = vec![W3::zero(); n];
        for m in 0..n {
            let prod = (g[m] as u128) * (g[m ^ delta] as u128);
            f[m] = W3::from_u128(prod);
        }
        walsh(&mut f);
        for k in 0..n {
            f[k] = f[k].mul_i64(hw[k]);
        }
        walsh(&mut f);
        for a in 0..n {
            let kval = f[a].shr(shift).low_u128();
            total = total.add(term(kval, w[a], w[a ^ delta]));
        }
    }
    total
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

struct SurfaceCount {
    even: Vec<u64>,
    odd: Vec<u64>,
    dim: usize,
}

fn count_surfaces(n: [usize; 3]) -> SurfaceCount {
    let vol = volume(n);
    let n_plaq = 3 * vol;
    assert!(n_plaq < 128);
    let rows = coboundary_rows(n);
    let basis = kernel_basis(&rows, n_plaq);
    for &vector in &basis {
        assert!(rows.iter().all(|row| (row & vector).count_ones() % 2 == 0));
    }
    if n[0] > 1 && n[1] > 1 && n[2] > 1 {
        let cube = cube_boundary(n, [0, 0, 0]);
        assert!(rows.iter().all(|row| (row & cube).count_ones() % 2 == 0));
    }
    let twist = twist_stack(n);
    assert_eq!(twist.count_ones() as usize, n[2]);
    let dim = basis.len();
    assert!(dim <= 26, "dim {} is past the enumeration bound", dim);
    let mut even = vec![0u64; n_plaq + 1];
    let mut odd = vec![0u64; n_plaq + 1];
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
    }
    SurfaceCount { even, odd, dim }
}

fn eval_sums(count: &SurfaceCount, big_a: u32, big_b: u32) -> (Big, Big) {
    let p = count.even.len() - 1;
    let mut even_sum = Big::zero();
    let mut odd_sum = Big::zero();
    let mut b_pow = Big::from_u64(1);
    for k in 0..=p {
        let a_pow = Big::pow_u32(big_a, p - k);
        let term_k = a_pow.mul_u32_big(&b_pow);
        even_sum = even_sum.add(&term_k.mul_u64(count.even[k]));
        odd_sum = odd_sum.add(&term_k.mul_u64(count.odd[k]));
        if k != p {
            b_pow = b_pow.mul_u32(big_b);
        }
    }
    let total = even_sum.add(&odd_sum);
    assert!(even_sum.cmp_big(&odd_sum) == Ordering::Greater);
    let twisted = even_sum.sub(&odd_sum);
    (total, twisted)
}

impl Big {
    fn mul_u64(&self, m: u64) -> Big {
        if m == 0 || self.d.is_empty() {
            return Big::zero();
        }
        let low = self.mul_u32(m as u32);
        let high = self.mul_u32((m >> 32) as u32).shift_limbs(1);
        low.add(&high)
    }

    fn mul_u32_big(&self, other: &Big) -> Big {
        // Used only as A^{p-k} * B^{k}, both nonnegative. Schoolbook through mul_u32.
        if self.d.is_empty() || other.d.is_empty() {
            return Big::zero();
        }
        let mut out = Big::zero();
        for (j, &limb) in other.d.iter().enumerate() {
            let part = self.mul_u32(limb).shift_limbs(j);
            out = out.add(&part);
        }
        out
    }
}

fn brute_3d(n: [usize; 3], big_a: u64, big_b: u64, twisted: bool) -> u128 {
    let n_links = 3 * volume(n);
    assert!(n_links <= 24);
    let plus = big_a + big_b;
    let minus = big_a - big_b;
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
                negatives ^= ((mask >> link) & 1) as u32;
            }
            let favorable = (negatives == 0) ^ flip;
            let factor = (if favorable { plus } else { minus }) as u128;
            weight = weight.checked_mul(factor).expect("brute weight");
        }
        total = total.checked_add(weight).expect("brute total");
    }
    total
}

fn reduced_from_trace(full: W6, n_links: usize) -> Big {
    let value = full.to_big();
    assert!(
        value.low_bits_clear(n_links),
        "transfer trace is not divisible by 2^(number of links)"
    );
    value.shr_bits(n_links)
}

struct Pair {
    n: usize,
    doubled: usize,
    plain: Big,
    vortex: Big,
    plain_double: Big,
    vortex_double: Big,
}

fn print_pair(detail: &str, pair: &Pair, failures: &mut u32) {
    let delta = ln_ratio(&pair.plain, &pair.vortex);
    let delta2 = ln_ratio(&pair.plain_double, &pair.vortex_double);
    let p = ln_ratio(&pair.plain.mul_self(), &pair.plain_double);
    let pv = ln_ratio(&pair.vortex.mul_self(), &pair.vortex_double);
    let gap = pv - p;
    let residual = (delta2 - 2.0 * delta) - gap;
    let left = pair.vortex.mul_self().mul_u32_big(&pair.plain_double);
    let right = pair.plain.mul_self().mul_u32_big(&pair.vortex_double);
    let gap_ord = left.cmp_big(&right);
    let ok = residual.abs() < 1e-8;
    if !ok {
        *failures += 1;
    }
    println!(
        "ROW transfer {} n={} N={} delta={} Delta={} Delta/delta={} Delta_sign={} residual={} {}",
        detail,
        pair.n,
        pair.doubled,
        sci(delta),
        sci(gap),
        sci(if delta == 0.0 { 0.0 } else { gap / delta }),
        match gap_ord {
            Ordering::Less => "negative",
            Ordering::Equal => "zero",
            Ordering::Greater => "positive",
        },
        sci(residual),
        if ok { "ok" } else { "FAIL" }
    );
}

impl Big {
    fn mul_self(&self) -> Big {
        self.mul_u32_big(self)
    }
}

fn mark(failures: &mut u32, name: &str, ok: bool) {
    println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
    if !ok {
        *failures += 1;
    }
}

fn trace_matches(full: W6, reduced: &Big, n_links: usize) -> bool {
    reduced_from_trace(full, n_links).cmp_big(reduced) == Ordering::Equal
}

fn main() {
    let mut failures = 0u32;
    println!("definitions:");
    println!("T(s, s') = W(s) * Gamma(s XOR s')");
    println!("W is the product of 01-plaquette weights on one slice");
    println!("Gamma sums the temporal links between two slices");
    println!("vortex: sign flip of B on the 01-plaquette at (0,0), every slice");
    println!("full partition function = 2^(3*volume) * reduced surface sum");

    // Walsh inversion: applying the transform twice multiplies by the length.
    let mut sample = [
        W3::from_u64(3),
        W3::from_u64(5).neg(),
        W3::from_u64(7),
        W3::from_u64(1),
    ];
    let original = [
        sample[0].low_i64(),
        sample[1].low_i64(),
        sample[2].low_i64(),
        sample[3].low_i64(),
    ];
    walsh(&mut sample);
    walsh(&mut sample);
    let mut round_ok = true;
    for i in 0..4 {
        if sample[i].shr(2).low_i64() != original[i] {
            round_ok = false;
        }
    }
    mark(&mut failures, "Walsh transform twice divides by 4", round_ok);

    let square = mul_u128(12, 13);
    mark(
        &mut failures,
        "12 * 13 in 256 bits",
        square[0] == 156 && square[1] == 0 && square[2] == 0 && square[3] == 0,
    );
    let wide = Big::from_u64(7).shift_limbs(2); // 7 * 2^64, stored as two zero u32s then the u64
    // from_u64(7).shift_limbs(2) is 7 * 2^{64}. low 64 bits clear, shift 64 returns 7.
    mark(
        &mut failures,
        "shift of 7 * 2^64 by 64 bits",
        wide.low_bits_clear(64) && wide.shr_bits(64).cmp_big(&Big::from_u64(7)) == Ordering::Equal,
    );

    let couplings = [(2u64, 1u64), (3, 1), (5, 1), (5, 4)];

    println!("-- direct state sum against the convolution, 2x2, sides 2 and 4 --");
    for &(big_a, big_b) in &couplings {
        for &twist in &[false, true] {
            let (w, g) = build_weights(2, 2, big_a, big_b, twist);
            let hw = hat_w(&w);
            let d2 = direct_tr2(&w, &g);
            let c2 = conv_tr2(&w, &g, &hw);
            let d4 = direct_tr4(&w, &g);
            let c4 = conv_tr4(&w, &g, &hw);
            let label = if twist { "vortex" } else { "plain" };
            mark(
                &mut failures,
                &format!("conv Tr(T^2) = direct {} A={} B={}", label, big_a, big_b),
                d2.to_big().cmp_big(&c2.to_big()) == Ordering::Equal,
            );
            mark(
                &mut failures,
                &format!("conv Tr(T^4) = direct {} A={} B={}", label, big_a, big_b),
                d4.to_big().cmp_big(&c4.to_big()) == Ordering::Equal,
            );
        }
    }

    println!("-- surface enumeration --");
    let shapes = [
        [2usize, 2, 2],
        [2, 2, 4],
        [2, 3, 2],
        [2, 3, 4],
    ];
    let mut geometries: Vec<([usize; 3], SurfaceCount)> = Vec::new();
    for shape in shapes {
        let count = count_surfaces(shape);
        let vol = volume(shape);
        let enumerated = count.even.iter().sum::<u64>() + count.odd.iter().sum::<u64>();
        println!(
            "GEOMETRY {}x{}x{} dim={} surfaces={}",
            shape[0], shape[1], shape[2], count.dim, enumerated
        );
        mark(
            &mut failures,
            &format!("dim = volume + 2 for {}x{}x{}", shape[0], shape[1], shape[2]),
            count.dim == vol + 2,
        );
        mark(
            &mut failures,
            &format!("Gray code covers the kernel {}x{}x{}", shape[0], shape[1], shape[2]),
            enumerated == (1u64 << count.dim),
        );
        geometries.push((shape, count));
    }

    println!("-- convolution trace against the surface sum --");
    let mut reduced: Vec<([usize; 3], u64, u64, bool, Big)> = Vec::new();
    for &(big_a, big_b) in &couplings {
        for &twist in &[false, true] {
            let label = if twist { "vortex" } else { "plain" };
            for &(n0, n1) in &[(2usize, 2usize), (2, 3)] {
                let (w, g) = build_weights(n0, n1, big_a, big_b, twist);
                let hw = hat_w(&w);
                for &n2 in &[2usize, 4] {
                    let shape = [n0, n1, n2];
                    let count = geometries
                        .iter()
                        .find(|(s, _)| *s == shape)
                        .map(|(_, c)| c)
                        .unwrap();
                    let (plain, vortex) = eval_sums(count, big_a as u32, big_b as u32);
                    let expect = if twist { &vortex } else { &plain };
                    let full = if n2 == 2 {
                        conv_tr2(&w, &g, &hw)
                    } else {
                        conv_tr4(&w, &g, &hw)
                    };
                    let n_links = 3 * volume(shape);
                    let got = reduced_from_trace(full, n_links);
                    mark(
                        &mut failures,
                        &format!(
                            "transfer {} {}x{}x{} A={} B={}",
                            label, n0, n1, n2, big_a, big_b
                        ),
                        got.cmp_big(expect) == Ordering::Equal,
                    );
                    reduced.push((shape, big_a, big_b, twist, got));
                }
            }
        }
    }

    // The direct 2x2 traces were already matched to the convolution.
    // Match those direct traces to the surface sum as well, so the
    // state sum, the convolution, and the surfaces agree on 2x2.
    println!("-- link sum against the surface sum on 2x2 x 1 and 2x2 x 2 --");
    for &shape in &[[2usize, 2, 1], [2, 2, 2]] {
        let count = count_surfaces(shape);
        let vol = volume(shape);
        mark(
            &mut failures,
            &format!("dim = volume + 2 for {}x{}x{}", shape[0], shape[1], shape[2]),
            count.dim == vol + 2,
        );
        for &(big_a, big_b) in &[(2u64, 1u64), (5, 4)] {
            let (plain, vortex) = eval_sums(&count, big_a as u32, big_b as u32);
            let scale = Big::pow_u32(2, 3 * vol);
            for &twist in &[false, true] {
                let expect = scale.mul_u32_big(if twist { &vortex } else { &plain });
                let got = Big::from_u128(brute_3d(shape, big_a, big_b, twist));
                let label = if twist { "vortex" } else { "plain" };
                mark(
                    &mut failures,
                    &format!(
                        "link sum {} {}x{}x{} A={} B={}",
                        label, shape[0], shape[1], shape[2], big_a, big_b
                    ),
                    got.cmp_big(&expect) == Ordering::Equal,
                );
            }
        }
    }

    println!("-- direct 2x2 state sum against the surface sum --");
    for &(big_a, big_b) in &couplings {
        for &twist in &[false, true] {
            let (w, g) = build_weights(2, 2, big_a, big_b, twist);
            let label = if twist { "vortex" } else { "plain" };
            for &n2 in &[2usize, 4] {
                let shape = [2usize, 2, n2];
                let count = geometries
                    .iter()
                    .find(|(s, _)| *s == shape)
                    .map(|(_, c)| c)
                    .unwrap();
                let (plain, vortex) = eval_sums(count, big_a as u32, big_b as u32);
                let expect = if twist { vortex } else { plain };
                let full = if n2 == 2 {
                    direct_tr2(&w, &g)
                } else {
                    direct_tr4(&w, &g)
                };
                mark(
                    &mut failures,
                    &format!("direct {} 2x2x{} A={} B={}", label, n2, big_a, big_b),
                    trace_matches(full, &expect, 3 * volume(shape)),
                );
            }
        }
    }

    println!("-- doubling rows from the transfer traces --");
    let planes = [(2usize, 2usize), (2, 3)];
    for &(n0, n1) in &planes {
        for &(big_a, big_b) in &couplings {
            let pick = |n2: usize, twist: bool| -> Big {
                reduced
                    .iter()
                    .find(|(s, a, b, t, _)| {
                        *s == [n0, n1, n2] && *a == big_a && *b == big_b && *t == twist
                    })
                    .map(|(_, _, _, _, v)| v.clone())
                    .unwrap()
            };
            let pair = Pair {
                n: 2,
                doubled: 4,
                plain: pick(2, false),
                vortex: pick(2, true),
                plain_double: pick(4, false),
                vortex_double: pick(4, true),
            };
            print_pair(
                &format!("L1={} L2={} A={} B={}", n0, n1, big_a, big_b),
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
