// YM-R116. Transfer traces on the 2x2 plane through side 8.
//
// T is the same 256-state matrix as in z2_tables.rs. Sides 2, 3, 4, and 6
// are recomputed and compared with the digits already recorded for those
// doublings. Side 8 is the next dyadic step. The matrix entries at the
// higher powers no longer fit in one machine word, so the squares are
// stored in fixed limbs.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R116/z2_side8.rs
//        -o grok-desk/build/z2_side8
//   nice -n 19 grok-desk/build/z2_side8

use std::cmp::Ordering;
use std::process::exit;

const N: usize = 256;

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
        if b == 0 || limb >= self.d.len() {
            return true;
        }
        self.d[limb] & ((1u32 << b) - 1) == 0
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
    fn from_limbs64(limbs: &[u64]) -> Big {
        let mut out = Big::zero();
        for (i, &limb) in limbs.iter().enumerate() {
            out = out.add(&Big::from_u64(limb).shift_limbs(2 * i));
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

fn ln_big(value: &Big) -> f64 {
    let (mant, shift) = split_pow2(value);
    mant.ln() + (shift as f64) * 2f64.ln()
}

fn ratio_f64(num: &Big, den: &Big) -> f64 {
    let (numerator, num_shift) = split_pow2(num);
    let (denominator, den_shift) = split_pow2(den);
    (numerator / denominator) * (2f64).powi(num_shift - den_shift)
}

fn ln_ratio(num: &Big, den: &Big) -> f64 {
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

fn spatial_bit(dir: usize, x0: usize, x1: usize) -> usize {
    dir * 4 + (x0 % 2) + 2 * (x1 % 2)
}

fn build_matrix(big_a: u64, big_b: u64, twist: bool) -> Vec<u64> {
    let plus = big_a + big_b;
    let minus = big_a - big_b;
    let mut spatial = [0u64; N];
    for state in 0..N {
        let mut weight = 1u64;
        for x0 in 0..2 {
            for x1 in 0..2 {
                let links = [
                    spatial_bit(0, x0, x1),
                    spatial_bit(1, x0 + 1, x1),
                    spatial_bit(0, x0, x1 + 1),
                    spatial_bit(1, x0, x1),
                ];
                let mut negatives = 0u32;
                for link in links {
                    negatives ^= ((state >> link) & 1) as u32;
                }
                let flip = twist && x0 == 0 && x1 == 0;
                let favorable = (negatives == 0) ^ flip;
                weight = weight
                    .checked_mul(if favorable { plus } else { minus })
                    .unwrap();
            }
        }
        spatial[state] = weight;
    }
    let mut gamma = [0u64; N];
    for mask in 0..N {
        let mut sum = 0u64;
        for tau in 0..16 {
            let mut weight = 1u64;
            for dir in 0..2 {
                for x0 in 0..2 {
                    for x1 in 0..2 {
                        let bit = spatial_bit(dir, x0, x1);
                        let head0 = (x0 + if dir == 0 { 1 } else { 0 }) % 2;
                        let head1 = (x1 + if dir == 1 { 1 } else { 0 }) % 2;
                        let tail = x0 + 2 * x1;
                        let head = head0 + 2 * head1;
                        let mut negatives = ((mask >> bit) & 1) as u32;
                        negatives ^= ((tau >> tail) & 1) as u32;
                        negatives ^= ((tau >> head) & 1) as u32;
                        weight = weight
                            .checked_mul(if negatives == 0 { plus } else { minus })
                            .unwrap();
                    }
                }
            }
            sum = sum.checked_add(weight).unwrap();
        }
        gamma[mask] = sum;
    }
    let mut matrix = vec![0u64; N * N];
    for s in 0..N {
        for sp in 0..N {
            matrix[s * N + sp] = spatial[s]
                .checked_mul(gamma[s ^ sp])
                .expect("T entry");
        }
    }
    matrix
}

fn square_u64(t: &[u64]) -> Vec<u128> {
    let mut out = vec![0u128; N * N];
    for i in 0..N {
        for k in 0..N {
            let aik = t[i * N + k] as u128;
            if aik == 0 {
                continue;
            }
            for j in 0..N {
                let prod = aik
                    .checked_mul(t[k * N + j] as u128)
                    .expect("T^2 product");
                out[i * N + j] = out[i * N + j].checked_add(prod).expect("T^2 sum");
            }
        }
    }
    out
}

fn mac(acc: &mut [u64], a: &[u64], b: &[u64]) {
    for i in 0..a.len() {
        if a[i] == 0 {
            continue;
        }
        let mut carry = 0u128;
        for j in 0..b.len() {
            let dest = i + j;
            assert!(dest < acc.len(), "limb product overflow");
            carry += acc[dest] as u128 + (a[i] as u128) * (b[j] as u128);
            acc[dest] = carry as u64;
            carry >>= 64;
        }
        let mut dest = i + b.len();
        while carry > 0 {
            assert!(dest < acc.len(), "limb carry overflow");
            carry += acc[dest] as u128;
            acc[dest] = carry as u64;
            carry >>= 64;
            dest += 1;
        }
    }
}

fn square_limbs(src: &[Vec<u64>], width: usize) -> Vec<Vec<u64>> {
    let mut out = vec![vec![0u64; width]; N * N];
    for i in 0..N {
        for k in 0..N {
            let aik = &src[i * N + k];
            if aik.iter().all(|&x| x == 0) {
                continue;
            }
            for j in 0..N {
                mac(&mut out[i * N + j], aik, &src[k * N + j]);
            }
        }
    }
    out
}

fn u128_to_limbs(x: u128) -> Vec<u64> {
    vec![x as u64, (x >> 64) as u64]
}

fn trace_u128(m: &[u128]) -> Big {
    let mut out = Big::zero();
    for i in 0..N {
        out = out.add(&Big::from_u64(m[i * N + i] as u64).add(
            &Big::from_u64((m[i * N + i] >> 64) as u64).shift_limbs(2),
        ));
    }
    out
}

fn trace_limbs(m: &[Vec<u64>]) -> Big {
    let mut out = Big::zero();
    for i in 0..N {
        out = out.add(&Big::from_limbs64(&m[i * N + i]));
    }
    out
}

fn trace_t3(t: &[u64], t2: &[u128]) -> Big {
    // Tr(T^3) = sum_{i,j} T_ij (T^2)_ji.
    let mut out = Big::zero();
    for i in 0..N {
        for j in 0..N {
            let left = t[i * N + j] as u128;
            let right = t2[j * N + i];
            let prod = mul_u128(left, right);
            out = out.add(&Big::from_limbs64(&prod));
        }
    }
    out
}

fn trace_t6(t2: &[u128], t4: &[Vec<u64>]) -> Big {
    // Tr(T^6) = sum_{i,j} (T^2)_ij (T^4)_ji.
    let mut out = Big::zero();
    for i in 0..N {
        for j in 0..N {
            let left = u128_to_limbs(t2[i * N + j]);
            let mut acc = vec![0u64; 6];
            mac(&mut acc, &left, &t4[j * N + i]);
            out = out.add(&Big::from_limbs64(&acc));
        }
    }
    out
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

fn reduced(full: &Big, n2: usize) -> Big {
    let bits = 12 * n2;
    assert!(full.low_bits_clear(bits), "not divisible by 2^(12 n2)");
    full.shr_bits(bits)
}

struct Row {
    n: usize,
    doubled: usize,
    plain: Big,
    vortex: Big,
    plain_double: Big,
    vortex_double: Big,
}

fn print_row(detail: &str, row: &Row, failures: &mut u32) {
    let delta = ln_ratio(&row.plain, &row.vortex);
    let delta2 = ln_ratio(&row.plain_double, &row.vortex_double);
    let gap = ln_ratio(&row.vortex.mul_self(), &row.vortex_double)
        - ln_ratio(&row.plain.mul_self(), &row.plain_double);
    let residual = (delta2 - 2.0 * delta) - gap;
    let left = row.vortex.mul_self().mul_big(&row.plain_double);
    let right = row.plain.mul_self().mul_big(&row.vortex_double);
    let sign = match left.cmp_big(&right) {
        Ordering::Less => "negative",
        Ordering::Equal => "zero",
        Ordering::Greater => "positive",
    };
    let ok = residual.abs() < 1e-8;
    if !ok {
        *failures += 1;
    }
    println!(
        "ROW 2x2 {} n={} N={} delta={} Delta={} Delta/delta={} Delta_sign={} residual={} {}",
        detail,
        row.n,
        row.doubled,
        sci(delta),
        sci(gap),
        sci(if delta == 0.0 { 0.0 } else { gap / delta }),
        sign,
        sci(residual),
        if ok { "ok" } else { "FAIL" }
    );
}

impl Big {
    fn mul_big(&self, other: &Big) -> Big {
        if self.d.is_empty() || other.d.is_empty() {
            return Big::zero();
        }
        let mut out = Big::zero();
        for (j, &limb) in other.d.iter().enumerate() {
            out = out.add(&self.mul_u32(limb).shift_limbs(j));
        }
        out
    }
    fn mul_self(&self) -> Big {
        self.mul_big(self)
    }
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
    println!("2x2 transfer matrix, 256 states, T_ij = W(i) * Gamma(i XOR j)");
    println!("reduced sum = Tr(T^n) / 2^(12 n)");
    println!("sides 2, 3, 4, 6 are controls; side 8 is new");

    let couplings = [(2u64, 1u64), (3, 1), (5, 1), (5, 4)];
    // Digits copied from the 2 -> 4 and 3 -> 6 rows of the earlier transcript.
    let expect_24 = [
        ("4.861180448063e-1", "-9.339216742916e-2"),
        ("6.052818894321e-2", "-8.078656932463e-3"),
        ("6.573733641536e-3", "-1.067775233979e-4"),
        ("2.956171358814e0", "1.157003589134e0"),
    ];
    let expect_36 = [
        ("7.075027981747e-1", "-1.678132885037e-1"),
        ("8.589653391349e-2", "-2.790369267026e-3"),
        ("9.786288746671e-3", "-1.226793774570e-5"),
        ("5.041513459479e0", "8.789740166036e-1"),
    ];

    let mut plain4 = Vec::new();
    let mut vortex4 = Vec::new();
    let mut plain8 = Vec::new();
    let mut vortex8 = Vec::new();

    for (index, &(big_a, big_b)) in couplings.iter().enumerate() {
        let mut got = Vec::new();
        for &twist in &[false, true] {
            let t = build_matrix(big_a, big_b, twist);
            let t2 = square_u64(&t);
            let t2_limbs: Vec<Vec<u64>> = t2.iter().copied().map(u128_to_limbs).collect();
            let t4 = square_limbs(&t2_limbs, 4);
            let t8 = square_limbs(&t4, 8);
            let r2 = reduced(&trace_u128(&t2), 2);
            let r3 = reduced(&trace_t3(&t, &t2), 3);
            let r4 = reduced(&trace_limbs(&t4), 4);
            let r6 = reduced(&trace_t6(&t2, &t4), 6);
            let r8 = reduced(&trace_limbs(&t8), 8);
            println!(
                "SIDE {} A={} B={} bits2={} bits4={} bits6={} bits8={}",
                if twist { "vortex" } else { "plain" },
                big_a,
                big_b,
                r2.bitlen(),
                r4.bitlen(),
                r6.bitlen(),
                r8.bitlen()
            );
            got.push((r2, r3, r4, r6, r8));
        }
        let row24 = Row {
            n: 2,
            doubled: 4,
            plain: got[0].0.clone(),
            vortex: got[1].0.clone(),
            plain_double: got[0].2.clone(),
            vortex_double: got[1].2.clone(),
        };
        let row36 = Row {
            n: 3,
            doubled: 6,
            plain: got[0].1.clone(),
            vortex: got[1].1.clone(),
            plain_double: got[0].3.clone(),
            vortex_double: got[1].3.clone(),
        };
        let row48 = Row {
            n: 4,
            doubled: 8,
            plain: got[0].2.clone(),
            vortex: got[1].2.clone(),
            plain_double: got[0].4.clone(),
            vortex_double: got[1].4.clone(),
        };
        print_row(&format!("A={} B={}", big_a, big_b), &row24, &mut failures);
        print_row(&format!("A={} B={}", big_a, big_b), &row36, &mut failures);
        print_row(&format!("A={} B={}", big_a, big_b), &row48, &mut failures);
        let d24 = ln_ratio(&row24.plain, &row24.vortex);
        let g24 = ln_ratio(&row24.vortex.mul_self(), &row24.vortex_double)
            - ln_ratio(&row24.plain.mul_self(), &row24.plain_double);
        let d36 = ln_ratio(&row36.plain, &row36.vortex);
        let g36 = ln_ratio(&row36.vortex.mul_self(), &row36.vortex_double)
            - ln_ratio(&row36.plain.mul_self(), &row36.plain_double);
        mark(
            &mut failures,
            &format!("digits 2->4 A={} B={}", big_a, big_b),
            sci(d24) == expect_24[index].0 && sci(g24) == expect_24[index].1,
        );
        mark(
            &mut failures,
            &format!("digits 3->6 A={} B={}", big_a, big_b),
            sci(d36) == expect_36[index].0 && sci(g36) == expect_36[index].1,
        );
        plain4.push(row48.plain.clone());
        vortex4.push(row48.vortex.clone());
        plain8.push(row48.plain_double.clone());
        vortex8.push(row48.vortex_double.clone());
        let quot = |z: &Big, zv: &Big, s: f64| ln_ratio(z, zv) / s;
        println!(
            "QUOT A={} B={} d4/4={} d8/8={}",
            big_a,
            big_b,
            sci(quot(&row48.plain, &row48.vortex, 4.0)),
            sci(quot(&row48.plain_double, &row48.vortex_double, 8.0))
        );
    }
    let _ = (plain4, vortex4, plain8, vortex8);

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
        exit(1);
    }
}
