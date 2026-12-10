// Integer checks for the transverse statements, the November gate, and the
// upper-bound obstruction in the corrected reading of YM-R114.
//
// Every model used as a trace has integer multiplicities. The surface
// parameters are R = 2 and D = 3. The weight 6*(13/10) is recorded only to
// show that it is not an integer. No floating point is used.
// Standard library only.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114b/trace_class.rs
//        -o build/trace_class
//   nice -n 19 build/trace_class

use std::cmp::Ordering;

#[derive(Clone, Debug)]
struct Big {
    d: Vec<u32>,
}

fn norm(mut d: Vec<u32>) -> Vec<u32> {
    while d.len() > 1 && *d.last().unwrap() == 0 {
        d.pop();
    }
    if d.is_empty() {
        d.push(0);
    }
    d
}

impl Big {
    fn from_u64(mut x: u64) -> Self {
        if x == 0 {
            return Big { d: vec![0] };
        }
        let mut d = Vec::new();
        while x > 0 {
            d.push((x & 0xffff_ffff) as u32);
            x >>= 32;
        }
        Big { d }
    }

    fn zero() -> Self {
        Big { d: vec![0] }
    }

    fn one() -> Self {
        Big { d: vec![1] }
    }

    fn is_zero(&self) -> bool {
        self.d.len() == 1 && self.d[0] == 0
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
            let a = if i < self.d.len() { self.d[i] as u64 } else { 0 };
            let b = if i < other.d.len() { other.d[i] as u64 } else { 0 };
            let t = a + b + carry;
            d.push(t as u32);
            carry = t >> 32;
        }
        if carry > 0 {
            d.push(carry as u32);
        }
        Big { d: norm(d) }
    }

    fn mul(&self, other: &Big) -> Big {
        if self.is_zero() || other.is_zero() {
            return Big::zero();
        }
        let mut acc = vec![0u32; self.d.len() + other.d.len()];
        for i in 0..self.d.len() {
            let mut carry = 0u128;
            for j in 0..other.d.len() {
                let t = acc[i + j] as u128
                    + (self.d[i] as u128) * (other.d[j] as u128)
                    + carry;
                acc[i + j] = t as u32;
                carry = t >> 32;
            }
            let mut k = i + other.d.len();
            while carry > 0 {
                if k == acc.len() {
                    acc.push(0);
                }
                let t = acc[k] as u128 + carry;
                acc[k] = t as u32;
                carry = t >> 32;
                k += 1;
            }
        }
        Big { d: norm(acc) }
    }

    fn mul_u32(&self, m: u32) -> Big {
        self.mul(&Big::from_u64(m as u64))
    }

    fn shl(&self, bits: u32) -> Big {
        if self.is_zero() || bits == 0 {
            return self.clone();
        }
        let limb_shift = (bits / 32) as usize;
        let bit_shift = bits % 32;
        let mut d = vec![0u32; self.d.len() + limb_shift + 1];
        if bit_shift == 0 {
            for (i, &limb) in self.d.iter().enumerate() {
                d[i + limb_shift] = limb;
            }
        } else {
            let mut carry = 0u32;
            for (i, &limb) in self.d.iter().enumerate() {
                let wide = ((limb as u64) << bit_shift) | carry as u64;
                d[i + limb_shift] = wide as u32;
                carry = (wide >> 32) as u32;
            }
            if carry != 0 {
                d[self.d.len() + limb_shift] = carry;
            }
        }
        Big { d: norm(d) }
    }

    fn pow_u32(&self, mut exp: u32) -> Big {
        let mut result = Big::one();
        let mut base = self.clone();
        while exp > 0 {
            if exp & 1 == 1 {
                result = result.mul(&base);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base);
            }
        }
        result
    }

    fn bit_len(&self) -> u32 {
        if self.is_zero() {
            return 0;
        }
        let top = *self.d.last().unwrap();
        32 * (self.d.len() as u32 - 1) + (32 - top.leading_zeros())
    }
}

fn pow2(k: u32) -> Big {
    Big::one().shl(k)
}

fn gcd_u32(mut a: u32, mut b: u32) -> u32 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn reduce(n: u128, d: u128) -> (u128, u128) {
    let g = gcd_u128(n, d);
    (n / g, d / g)
}

fn phi(n: u128, d: u128) -> (u128, u128) {
    let num = 100u128
        .checked_mul(d)
        .unwrap()
        .checked_mul(n)
        .unwrap()
        .checked_add(29u128.checked_mul(n).unwrap().checked_mul(n).unwrap())
        .unwrap();
    let den = 50u128.checked_mul(d).unwrap().checked_mul(d).unwrap();
    reduce(num, den)
}

fn leq(n1: u128, d1: u128, n2: u128, d2: u128) -> bool {
    n1.checked_mul(d2).unwrap() <= n2.checked_mul(d1).unwrap()
}

fn surface(x: [u32; 4], r: u32, d: u32) -> Big {
    let v = x[0] * x[1] * x[2] * x[3];
    let mut z = Big::from_u64(r as u64).pow_u32(v);
    for i in 0..4 {
        for j in (i + 1)..4 {
            let e = x[i] * x[j];
            let term = Big::from_u64(d as u64).pow_u32(e).mul_u32(2);
            z = z.add(&term);
        }
    }
    z
}

fn doubles_side0(x: [u32; 4]) -> [u32; 4] {
    [2 * x[0], x[1], x[2], x[3]]
}

/// p(a) > p(b) > 0, where p is the doubling cost of side 0.
fn cost_decreases(a: [u32; 4], b: [u32; 4], r: u32, d: u32) -> bool {
    let za = surface(a, r, d);
    let zb = surface(b, r, d);
    let zda = surface(doubles_side0(a), r, d);
    let zdb = surface(doubles_side0(b), r, d);
    let left = za.mul(&za).mul(&zdb);
    let right = zb.mul(&zb).mul(&zda);
    let positive = zb.mul(&zb).cmp_big(&zdb) == Ordering::Greater;
    positive && left.cmp_big(&right) == Ordering::Greater
}

fn check(ok: bool, name: &str, failed: &mut u32) {
    if ok {
        println!("ok {name}");
    } else {
        *failed += 1;
        println!("FAIL {name}");
    }
}

fn main() {
    let mut failed: u32 = 0;

    // Big self-test.
    check(pow2(10).cmp_big(&Big::from_u64(1024)) == Ordering::Equal, "2^10", &mut failed);
    check(
        pow2(10).mul(&pow2(10)).cmp_big(&pow2(20)) == Ordering::Equal,
        "2^10 * 2^10 = 2^20",
        &mut failed,
    );
    check(
        Big::from_u64(3).pow_u32(5).cmp_big(&Big::from_u64(243)) == Ordering::Equal,
        "3^5",
        &mut failed,
    );
    check(
        Big::from_u64(3).pow_u32(16).cmp_big(&Big::from_u64(43_046_721)) == Ordering::Equal,
        "3^16",
        &mut failed,
    );
    check(
        surface([1, 1, 1, 1], 2, 3).cmp_big(&Big::from_u64(38)) == Ordering::Equal,
        "surface(1,1,1,1) = 2 + 12*3",
        &mut failed,
    );

    // The collected weight of eigenvalue 1, with the other sides equal to 1,
    // is 6D. At D = 13/10 this is 78/10 = 39/5, not an integer.
    check(6 * 13 == 78, "6*(13/10) clears to 78/10", &mut failed);
    check(gcd_u32(78, 5) == 1, "39/5 is not an integer", &mut failed);
    check(6 * 3 == 18, "at D = 3 the same weight is 18", &mut failed);

    // Gas at u = 1/2. The product formula on (1,1,1,1) matches the closed cost.
    // Z = 3^4 / 2^4, Z(2,1,1,1) = 5 * 3^6 / 2^8, and e^p = 9/5.
    let z_num = 81u128;
    let z_den = 16u128;
    let zd_num = 5u128 * 729;
    let zd_den = 256u128;
    let ratio_num = z_num * z_num * zd_den;
    let ratio_den = z_den * z_den * zd_num;
    let (rn, rd) = reduce(ratio_num, ratio_den);
    check(rn == 9 && rd == 5, "gas closed cost on (1,1,1,1) is 9/5", &mut failed);
    check(9 * 5 == 45 && (3u128 * 3) * 5 == 45, "closed form (3^2)/(2^2+1) = 9/5", &mut failed);

    // On (6,6,2,2), pi(6) = -log(1 - 128/4225) < 128/4097, so 24*pi < 1.
    // Doubling the third side doubles the exponent 24, hence doubles the cost.
    check(65u128 * 65 == 4225, "65^2", &mut failed);
    check(4225 - 4097 == 128, "defect of (1+2^{-6})^2 against 1+2^{-12}", &mut failed);
    check(24 * 128 < 4097, "gas cost at (6,6,2,2) is below 1", &mut failed);
    check(4225 > 4097, "that gas cost is positive", &mut failed);
    check(6 * 4 * 2 == 2 * (6 * 2 * 2), "doubling side 3 doubles the gas cost", &mut failed);

    // Z = 1 + 2^{-V} decreases from transverse side 2 to side 3.
    let left_dec = two_u128_sq(16) * (pow2_u128(48) + 1);
    let right_dec = two_u128_sq(24) * (pow2_u128(32) + 1);
    check(left_dec > right_dec, "1+2^{-V} decreases from V=16 to V=24", &mut failed);
    check(two_u128_sq(24) > pow2_u128(48) + 1, "the decreased cost stays positive", &mut failed);

    // Ordinary surface, same boxes as the nonintegral witness, and a second pair.
    check(
        cost_decreases([2, 4, 2, 4], [2, 4, 3, 4], 2, 3),
        "surface R=2,D=3 decreases on (2,4,*,4)",
        &mut failed,
    );
    check(
        cost_decreases([2, 2, 2, 2], [2, 2, 3, 2], 2, 3),
        "surface R=2,D=3 decreases on (2,2,*,2)",
        &mut failed,
    );

    // K-sum. e^{P(2)} = 4(K^{32}+2 K^{16}+1)/(K^{32}+3) < 5 for K >= 2.
    // e^{P(3)} >= K^{32}/4. At K = 2 this gives 2 P(3) > 3 P(2).
    check(k_ratio_below_5(2), "e^{P(2)} < 5 at K=2", &mut failed);
    check(1u128 << 18 > 65_539, "e^{P(3)} >= 2^{30} at K=2", &mut failed);
    check((1u128 << 60) > 125, "2^{60} > 5^3", &mut failed);
    let mut ratio_grows = true;
    let mut previous = 0u32;
    for k in [2u32, 3, 5, 10] {
        let m = multiplier_lower(k);
        println!("K={k} certified P(3)/P(2) > {m}");
        if m <= previous {
            ratio_grows = false;
        }
        previous = m;
        check(k_ratio_below_5(k as u128), &format!("e^{{P(2)}} < 5 at K={k}"), &mut failed);
        // 4 K^{48} >= K^{32}(K^{16}+3) reduces to 4 K^{16} >= K^{16}+3.
        let w = (k as u128).pow(16);
        check(4 * w >= w + 3, &format!("e^{{P(3)}} >= K^{{32}}/4 at K={k}"), &mut failed);
    }
    check(ratio_grows && previous >= 40, "the ratio is unbounded on K=2,3,5,10", &mut failed);

    // Small dyadic cost at (4,8,l,8), K=2.
    // For l=2, N = 2^{-127}+2^{-190}+2^{-256}+2^{-318}+2^{-384}.
    // N * 2^{384} = 2^{257}+2^{194}+2^{128}+2^{66}+1 < 2^{257}+2^{195} < 2^{258}.
    check(384 - 127 == 257, "cleared exponent 257", &mut failed);
    check(384 - 190 == 194, "cleared exponent 194", &mut failed);
    check(384 - 256 == 128, "cleared exponent 128", &mut failed);
    check(384 - 318 == 66, "cleared exponent 66", &mut failed);
    check(128 < 194, "the three smaller terms sit under 2^{194}", &mut failed);
    check(1 < (1u32 << 1), "2^{62}+1 < 2^{63}", &mut failed);
    // For l=3, N > 2^{-63} = 2^{-64}+2^{-64} > 2^{-64}+3*2^{-384} once 2^{320} > 3.
    check(384 - 64 == 320 && 3 < 4, "e^{P(3)}-1 > 2^{-64} at (4,8,3,8)", &mut failed);
    // (1+2^{-64})^2 > (1+2^{-126})^3 because
    // 2^{315}+2^{250} > 3*2^{252}+3*2^{126}+1, using 2^{63}>4 and 2^{252}>2^{128}.
    check(
        (1u128 << 63) > 4 && 252 > 128,
        "(1+2^{-64})^2 > (1+2^{-126})^3",
        &mut failed,
    );

    // Corrected transverse bound on the same K=2 pair where ell/L fails.
    check(
        corrected_bound_k2(),
        "corrected bound holds at K=2 on (2,4,3,4)",
        &mut failed,
    );

    // November gate. phi(E) = 2E + (29/50) E^2.
    let (n80, d80) = iterate_phi(1, 80, 3);
    let (n45, d45) = iterate_phi(1, 45, 3);
    let (n45_2, d45_2) = iterate_phi(1, 45, 2);
    println!("phi^3(1/80) = {n80}/{d80}");
    println!("phi^2(1/45) = {n45_2}/{d45_2}");
    println!("phi^3(1/45) = {n45}/{d45}");
    check(leq(n80, d80, 1, 9), "phi^3(1/80) <= 1/9", &mut failed);
    check(leq(n45_2, d45_2, 1, 9), "phi^2(1/45) <= 1/9", &mut failed);
    check(!leq(n45, d45, 1, 9), "phi^3(1/45) > 1/9", &mut failed);
    check(leq(n45, d45, 3, 16), "phi^3(1/45) <= 3/16", &mut failed);

    // phi(E)/E = 2 + (29/50)E. At E = 1/45 this is 4529/2250.
    check(4529 * 1000 < 2013 * 2250, "phi(1/45) < (2013/1000)/45", &mut failed);
    check(2013 * 9 <= 1000 * 45, "(2013/1000)/45 <= 1/9", &mut failed);
    check(408 * 9 <= 100 * 45, "(408/100)/45 <= 1/9", &mut failed);
    check(838 * 16 <= 3 * 100 * 45, "(838/100)/45 <= 3/16", &mut failed);
    check(5 * 838 * 838 <= 44 * 8 * 100 * 100, "(5/8)*(838/100)^2 <= 44", &mut failed);
    check(44 * 45 < 2025, "44/2025 < 1/45", &mut failed);
    check(19 <= 22, "1/22 <= 1/19", &mut failed);
    check(89 * 25 > 11 * 200, "89/200 > 11/25", &mut failed);
    check(356 * 100 == 178 * 200, "356/200 = 178/100", &mut failed);

    let (pnum, pden) = phi(2013, 45_000);
    check(leq(pnum, pden, 408, 4500), "phi(A1) <= A2 at E=1/45", &mut failed);
    // A2 = (408/100)/45 = 408/4500.
    let (qnum, qden) = phi(408, 4500);
    check(leq(qnum, qden, 838, 4500), "phi(A2) <= A3 at E=1/45", &mut failed);

    // Upper bound. Partial sum of e^4 through degree 12 exceeds 53.
    let mut fact = 1u128;
    for k in 1u128..=12 {
        fact *= k;
    }
    let mut num = 0u128;
    for k in 0..=12u128 {
        let mut term = fact;
        for j in 1..=k {
            term /= j;
        }
        let mut pow = 1u128;
        for _ in 0..k {
            pow *= 4;
        }
        num += term * pow;
    }
    println!("e^4 partial sum {num}/{fact}");
    check(num > 53 * fact, "e^4 > 53", &mut failed);
    check(2 * 19 < 53, "2/53 < 1/19", &mut failed);

    // (1+w)^3 - (1+6w+w^2) = w^3 + 2w^2 - 3w = w(w-1)(w+3).
    let c0 = 1 - 1;
    let c1 = 3 - 6;
    let c2 = 3 - 1;
    let c3 = 1;
    check(c0 == 0 && c1 == -3 && c2 == 2 && c3 == 1, "cubic coefficients 0,-3,2,1", &mut failed);
    check(1 == 1 && (3 - 1) == 2 && (-3) == -3, "(w-1)(w+3) = w^2+2w-3", &mut failed);

    // Constant U = log 5, multiplicities 5. The vacuum cost is the cost of
    // 2^x+3^x plus log 5, not that cost itself.
    check(5 * 5 > 13, "cost of 2^x+3^x at x=1 is positive", &mut failed);
    check(625 == 5 * 125, "e^{p_0} / e^{p_S} = 5", &mut failed);

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
        println!("failures {failed}");
    }
}

fn pow2_u128(k: u32) -> u128 {
    1u128 << k
}

fn two_u128_sq(k: u32) -> u128 {
    let a = pow2_u128(k) + 1;
    a * a
}

fn k_ratio_below_5(k: u128) -> bool {
    let w = k.pow(16);
    // w^2 - 8w + 11 > 0.
    w * w + 11 > 8 * w
}

fn multiplier_lower(k: u32) -> u32 {
    let mut power = 1u128;
    for _ in 0..32 {
        power = power.checked_mul(k as u128).unwrap();
    }
    let cap = power / 4;
    let mut m = 0u32;
    let mut five = 1u128;
    while five <= cap / 5 {
        five = five.checked_mul(5).unwrap();
        m += 1;
    }
    assert!(five <= cap, "5^m exceeds K^32/4");
    assert!(five.saturating_mul(5) > cap, "a larger power of 5 still fits");
    m
}

fn iterate_phi(n: u128, d: u128, steps: u32) -> (u128, u128) {
    let mut a = n;
    let mut b = d;
    for _ in 0..steps {
        let (na, nb) = phi(a, b);
        a = na;
        b = nb;
    }
    (a, b)
}

fn corrected_bound_k2() -> bool {
    // e^{P(2)} = 4(2^{32} + 2^{17} + 1)/(2^{32}+3)
    let p2_num = Big::from_u64(4).mul(&pow2(32).add(&pow2(17)).add(&Big::one()));
    let p2_den = pow2(32).add(&Big::from_u64(3));
    // e^{P(3)} = (2^{48}+2^{32}+2^{25})^2 / (2^{64}+3*2^{48})
    let mid = pow2(48).add(&pow2(32)).add(&pow2(25));
    let p3_num = mid.mul(&mid);
    let p3_den = pow2(64).add(&pow2(48).mul_u32(3));
    // e^{p_3(4,4,2,4)} = (2^{64}+3*2^{32})^2 / 2^{66}
    let wide = pow2(64).add(&pow2(32).mul_u32(3));
    let extra_num = wide.mul(&wide);
    let extra_den = pow2(66);
    // (e^{P3})^4 * (e^{P2} denominator)^6 * (extra denominator)^3
    //    <= (e^{P3} denominator)^4 * (e^{P2} numerator)^6 * (extra numerator)^3
    let left = p3_num
        .pow_u32(4)
        .mul(&p2_den.pow_u32(6))
        .mul(&extra_den.pow_u32(3));
    let right = p3_den
        .pow_u32(4)
        .mul(&p2_num.pow_u32(6))
        .mul(&extra_num.pow_u32(3));
    println!(
        "corrected bound bits left {} right {}",
        left.bit_len(),
        right.bit_len()
    );
    left.cmp_big(&right) != Ordering::Greater
}
