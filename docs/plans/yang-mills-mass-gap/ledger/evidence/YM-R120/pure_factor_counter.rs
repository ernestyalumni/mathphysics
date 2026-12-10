// Counterexample to the pure factor on boxes whose sides are at least 2t.
// Z = R^{x_1} + sum_i K^{V/x_i}, with K = 2 and R = 2^{16}.
// The seed cost at t = 1 is strictly less than 1/80, and
// p_1(4,8,3,8) > (3/2) p_1(4,8,2,8).
// Both boxes have every side at least 2. The trace is ordinary in every direction.
// It is not permutation invariant.
//
// Locks, checked before the counterexample is accepted:
//   a pure volume has equal costs, so the cleared comparison is equality;
//   the pure four-power sum breaks the factor and has seed cost above log 2;
//   R = 2^{15} has seed cost above 1/80, so it is not charged against the claim.
// A second parameter, R = 2^{20}, meets the seed screen and breaks the same factor.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_counter.rs
//        -o build/pure_factor_counter
//   nice -n 19 build/pure_factor_counter
// The binary is written in a scratch folder outside the repository.

use std::cmp::Ordering;
use std::io::{self, Write};

#[derive(Clone)]
struct Big {
    d: Vec<u64>,
}

fn check(cond: bool, name: &str, failed: &mut u32) {
    if cond {
        println!("ok {name}");
    } else {
        *failed += 1;
        println!("FAIL {name}");
    }
    let _ = io::stdout().flush();
}

fn zero() -> Big {
    Big { d: Vec::new() }
}

fn from_u64(n: u64) -> Big {
    if n == 0 {
        zero()
    } else {
        Big { d: vec![n] }
    }
}

fn normalize(d: &mut Vec<u64>) {
    while d.last() == Some(&0) {
        d.pop();
    }
}

fn cmp(a: &Big, b: &Big) -> Ordering {
    if a.d.len() != b.d.len() {
        return a.d.len().cmp(&b.d.len());
    }
    for i in (0..a.d.len()).rev() {
        if a.d[i] != b.d[i] {
            return a.d[i].cmp(&b.d[i]);
        }
    }
    Ordering::Equal
}

fn add(a: &Big, b: &Big) -> Big {
    let n = a.d.len().max(b.d.len());
    let mut d = Vec::with_capacity(n + 1);
    let mut carry = 0u128;
    for i in 0..n {
        let av = if i < a.d.len() { a.d[i] as u128 } else { 0 };
        let bv = if i < b.d.len() { b.d[i] as u128 } else { 0 };
        let t = av + bv + carry;
        d.push(t as u64);
        carry = t >> 64;
    }
    if carry > 0 {
        d.push(carry as u64);
    }
    normalize(&mut d);
    Big { d }
}

fn sub(a: &Big, b: &Big) -> Big {
    let mut d = a.d.clone();
    let mut borrow = 0i128;
    for i in 0..d.len() {
        let bv = if i < b.d.len() { b.d[i] as i128 } else { 0 };
        let mut t = d[i] as i128 - bv - borrow;
        if t < 0 {
            t += 1i128 << 64;
            borrow = 1;
        } else {
            borrow = 0;
        }
        d[i] = t as u64;
    }
    if borrow != 0 {
        panic!("subtraction underflow");
    }
    normalize(&mut d);
    Big { d }
}

fn mul(a: &Big, b: &Big) -> Big {
    if a.d.is_empty() || b.d.is_empty() {
        return zero();
    }
    let mut d = vec![0u64; a.d.len() + b.d.len()];
    for i in 0..a.d.len() {
        let mut carry = 0u128;
        for j in 0..b.d.len() {
            let t = carry + d[i + j] as u128 + (a.d[i] as u128) * (b.d[j] as u128);
            d[i + j] = t as u64;
            carry = t >> 64;
        }
        let mut k = i + b.d.len();
        while carry > 0 {
            if k == d.len() {
                d.push(0);
            }
            let t = carry + d[k] as u128;
            d[k] = t as u64;
            carry = t >> 64;
            k += 1;
        }
    }
    normalize(&mut d);
    Big { d }
}

fn pow_u(base: u32, exp: u64) -> Big {
    if exp == 0 {
        return from_u64(1);
    }
    if base == 0 {
        return zero();
    }
    let mut result = from_u64(1);
    let mut b = from_u64(u64::from(base));
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 {
            result = mul(&result, &b);
        }
        e >>= 1;
        if e > 0 {
            b = mul(&b, &b);
        }
    }
    result
}

fn pow_big(base: &Big, exp: u64) -> Big {
    if exp == 0 {
        return from_u64(1);
    }
    let mut result = from_u64(1);
    let mut b = base.clone();
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 {
            result = mul(&result, &b);
        }
        e >>= 1;
        if e > 0 {
            b = mul(&b, &b);
        }
    }
    result
}

fn shl_pow2(exp: u64) -> Big {
    let limbs = (exp / 64) as usize;
    let bit = exp % 64;
    let mut d = vec![0u64; limbs + 1];
    d[limbs] = 1u64 << bit;
    Big { d }
}

fn vol(x: [u32; 4]) -> u64 {
    u64::from(x[0]) * u64::from(x[1]) * u64::from(x[2]) * u64::from(x[3])
}

fn z_model(r_exp: u32, k: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    let mut z = pow_u(2, u64::from(r_exp) * u64::from(x[0]));
    for i in 0..4 {
        z = add(&z, &pow_u(k, v / u64::from(x[i])));
    }
    z
}

fn z_pure(k: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    let mut z = zero();
    for i in 0..4 {
        z = add(&z, &pow_u(k, v / u64::from(x[i])));
    }
    z
}

fn z_volume(base: u32, x: [u32; 4]) -> Big {
    pow_u(base, vol(x))
}

fn pure_ord(z_l: &Big, z_dl: &Big, z_ell: &Big, z_dell: &Big, l: u32, ell: u32) -> Ordering {
    let left = mul(&pow_big(z_ell, 2 * u64::from(l)), &pow_big(z_dl, u64::from(ell)));
    let right = mul(&pow_big(z_dell, u64::from(l)), &pow_big(z_l, 2 * u64::from(ell)));
    cmp(&left, &right)
}

fn double_side(x: [u32; 4], idx: usize) -> [u32; 4] {
    let mut y = x;
    y[idx] *= 2;
    y
}

fn with_side(x: [u32; 4], idx: usize, val: u32) -> [u32; 4] {
    let mut y = x;
    y[idx] = val;
    y
}

fn inside_81(z_s: &Big, z_d: &Big) -> bool {
    cmp(
        &mul(&from_u64(80), &mul(z_s, z_s)),
        &mul(&from_u64(81), z_d),
    ) == Ordering::Less
}

fn above_161(z_s: &Big, z_d: &Big) -> bool {
    cmp(
        &mul(&from_u64(159), &mul(z_s, z_s)),
        &mul(&from_u64(161), z_d),
    ) == Ordering::Greater
}

fn above_log2(z_s: &Big, z_d: &Big) -> bool {
    cmp(&mul(z_s, z_s), &mul(&from_u64(2), z_d)) == Ordering::Greater
}

fn main() {
    let mut failed = 0u32;

    let a = [4u32, 8, 2, 8];
    let a3 = [4u32, 8, 3, 8];
    let da = double_side(a, 0);
    let da3 = double_side(a3, 0);

    let vol_a = z_volume(2, a);
    let vol_da = z_volume(2, da);
    let vol_a3 = z_volume(2, a3);
    let vol_da3 = z_volume(2, da3);
    check(
        pure_ord(&vol_a, &vol_da, &vol_a3, &vol_da3, 2, 3) == Ordering::Equal,
        "lock: pure volume has equal costs, comparison Equal",
        &mut failed,
    );

    let pure_a = z_pure(2, a);
    let pure_da = z_pure(2, da);
    let pure_a3 = z_pure(2, a3);
    let pure_da3 = z_pure(2, da3);
    check(
        pure_ord(&pure_a, &pure_da, &pure_a3, &pure_da3, 2, 3) == Ordering::Greater,
        "lock: pure sum breaks 3/2 at (4,8,3,8) against (4,8,2,8)",
        &mut failed,
    );
    let seed = [1u32, 2, 2, 2];
    let seed_d = [2u32, 2, 2, 2];
    check(
        above_log2(&z_pure(2, seed), &z_pure(2, seed_d)),
        "lock: pure sum has seed cost above log 2",
        &mut failed,
    );

    check(304u64 * 304 == 92_416, "304^2 = 92416", &mut failed);
    check(92_416 - 1_024 == 91_392, "304^2 - 1024 = 91392", &mut failed);
    check(2 * 304 == 608, "2*304 = 608", &mut failed);
    check(1u64 << 15 == 32_768, "2^15 = 32768", &mut failed);
    check(1u64 << 16 == 65_536, "2^16 = 65536", &mut failed);
    check(1u64 << 20 == 1_048_576, "2^20 = 1048576", &mut failed);
    check(80 > 2, "1/2 > 1/80", &mut failed);
    check(1u64 << 62 > 3, "2^62 > 3", &mut failed);

    let r15 = 1u64 << 15;
    let num15 = 608 * r15 + 91_392;
    let den15 = r15 * r15 + 1_024;
    check(
        159 * (r15 + 304) * (r15 + 304) > 161 * den15,
        "lock: R = 2^15 has 159 Z_s^2 > 161 Z_d",
        &mut failed,
    );
    check(num15 == 608 * r15 + 91_392, "R = 2^15 numerator identity", &mut failed);
    let z15s = z_model(15, 2, seed);
    let z15d = z_model(15, 2, seed_d);
    check(
        cmp(&z15s, &from_u64(r15 + 304)) == Ordering::Equal,
        "R = 2^15 seed value",
        &mut failed,
    );
    check(
        cmp(&z15d, &from_u64(den15)) == Ordering::Equal,
        "R = 2^15 doubled seed value",
        &mut failed,
    );
    check(
        above_161(&z15s, &z15d),
        "lock: R = 2^15 is above 1/80, not a counterexample",
        &mut failed,
    );

    let r = 1u64 << 16;
    let num = 608 * r + 91_392;
    check(80 * num < r * r, "80*(608 R + 91392) < R^2 at R = 2^16", &mut failed);
    let z_s = z_model(16, 2, seed);
    let z_sd = z_model(16, 2, seed_d);
    check(
        cmp(&z_s, &from_u64(r + 304)) == Ordering::Equal,
        "seed Z = R + 304",
        &mut failed,
    );
    check(
        cmp(&z_sd, &add(&pow_u(2, 32), &from_u64(1024))) == Ordering::Equal,
        "doubled seed Z = R^2 + 1024",
        &mut failed,
    );
    check(inside_81(&z_s, &z_sd), "seed screen 80 Z_s^2 < 81 Z_d", &mut failed);

    let z_a = z_model(16, 2, a);
    let z_da = z_model(16, 2, da);
    let z_a3 = z_model(16, 2, a3);
    let z_da3 = z_model(16, 2, da3);

    let three_64 = add(&add(&shl_pow2(64), &shl_pow2(64)), &shl_pow2(64));
    let expect_a = add(&add(&shl_pow2(256), &shl_pow2(128)), &three_64);
    check(
        cmp(&z_a, &expect_a) == Ordering::Equal,
        "Z(4,8,2,8) = 2^256 + 2^128 + 3*2^64",
        &mut failed,
    );
    let expect_da = add(&shl_pow2(512), &shl_pow2(130));
    check(
        cmp(&z_da, &expect_da) == Ordering::Equal,
        "Z(8,8,2,8) = 2^512 + 2^130",
        &mut failed,
    );
    let expect_a3 = add(
        &add(&add(&shl_pow2(256), &shl_pow2(192)), &shl_pow2(97)),
        &shl_pow2(64),
    );
    check(
        cmp(&z_a3, &expect_a3) == Ordering::Equal,
        "Z(4,8,3,8) = 2^256 + 2^192 + 2^97 + 2^64",
        &mut failed,
    );
    let expect_da3 = add(
        &add(&shl_pow2(512), &mul(&from_u64(3), &shl_pow2(192))),
        &shl_pow2(128),
    );
    check(
        cmp(&z_da3, &expect_da3) == Ordering::Equal,
        "Z(8,8,3,8) = 2^512 + 3*2^192 + 2^128",
        &mut failed,
    );

    let square = add(
        &add(
            &add(&shl_pow2(512), &shl_pow2(385)),
            &mul(&from_u64(3), &shl_pow2(321)),
        ),
        &add(
            &add(&shl_pow2(256), &mul(&from_u64(6), &shl_pow2(192))),
            &mul(&from_u64(9), &shl_pow2(128)),
        ),
    );
    check(
        cmp(&mul(&z_a, &z_a), &square) == Ordering::Equal,
        "square expansion at (4,8,2,8)",
        &mut failed,
    );
    let diff = sub(&mul(&z_a, &z_a), &z_da);
    check(
        cmp(&diff, &shl_pow2(386)) == Ordering::Less,
        "Z(A)^2 - Z(DA) < 2^386",
        &mut failed,
    );
    check(
        cmp(&z_da, &shl_pow2(512)) == Ordering::Greater,
        "Z(DA) > 2^512",
        &mut failed,
    );

    let low_square = add(
        &add(&shl_pow2(512), &shl_pow2(449)),
        &shl_pow2(384),
    );
    let floor = add(&shl_pow2(256), &shl_pow2(192));
    check(
        cmp(&mul(&floor, &floor), &low_square) == Ordering::Equal,
        "(2^256 + 2^192)^2 = 2^512 + 2^449 + 2^384",
        &mut failed,
    );
    check(
        cmp(&z_a3, &floor) == Ordering::Greater,
        "Z(A3) > 2^256 + 2^192",
        &mut failed,
    );
    let diff3 = sub(&mul(&z_a3, &z_a3), &z_da3);
    check(
        cmp(&diff3, &shl_pow2(449)) == Ordering::Greater,
        "Z(A3)^2 - Z(DA3) > 2^449",
        &mut failed,
    );
    check(
        cmp(
            &add(&mul(&from_u64(3), &shl_pow2(192)), &shl_pow2(128)),
            &shl_pow2(194),
        ) == Ordering::Less,
        "3*2^192 + 2^128 < 2^194",
        &mut failed,
    );
    check(
        cmp(&shl_pow2(513), &add(&shl_pow2(512), &shl_pow2(194))) == Ordering::Greater,
        "2^513 > 2^512 + 2^194",
        &mut failed,
    );
    check(
        cmp(&z_da3, &shl_pow2(512)) == Ordering::Greater,
        "Z(DA3) > 2^512",
        &mut failed,
    );
    check(
        cmp(&diff3, &shl_pow2(451)) == Ordering::Less,
        "Z(A3)^2 - Z(DA3) < 2^451",
        &mut failed,
    );

    check(
        pure_ord(&z_a, &z_da, &z_a3, &z_da3, 2, 3) == Ordering::Greater,
        "exact: p_1(4,8,3,8) > (3/2) p_1(4,8,2,8)",
        &mut failed,
    );

    let eig = add(
        &add(
            &add(&pow_u(2, 64), &shl_pow2(128)),
            &pow_u(2, 64),
        ),
        &add(&pow_u(2, 256), &pow_u(2, 64)),
    );
    check(
        cmp(&eig, &z_a) == Ordering::Equal,
        "direction 1 at (4,8,2,8): eigenvalues reproduce Z",
        &mut failed,
    );

    let z20s = z_model(20, 2, seed);
    let z20d = z_model(20, 2, seed_d);
    check(
        inside_81(&z20s, &z20d),
        "R = 2^20 meets 80 Z_s^2 < 81 Z_d",
        &mut failed,
    );
    let z20a = z_model(20, 2, a);
    let z20da = z_model(20, 2, da);
    let z20a3 = z_model(20, 2, a3);
    let z20da3 = z_model(20, 2, da3);
    check(
        pure_ord(&z20a, &z20da, &z20a3, &z20da3, 2, 3) == Ordering::Greater,
        "R = 2^20 also breaks 3/2 on the same boxes",
        &mut failed,
    );

    let b = with_side(a, 2, 4);
    let zb = z_model(16, 2, b);
    let zdb = z_model(16, 2, double_side(b, 0));
    let expect_b = add(
        &add(&shl_pow2(257), &shl_pow2(129)),
        &shl_pow2(64),
    );
    let expect_db = add(
        &add(&shl_pow2(512), &mul(&from_u64(3), &shl_pow2(256))),
        &shl_pow2(128),
    );
    check(
        cmp(&zb, &expect_b) == Ordering::Equal,
        "Z(4,8,4,8) = 2^257 + 2^129 + 2^64",
        &mut failed,
    );
    check(
        cmp(&zdb, &expect_db) == Ordering::Equal,
        "Z(8,8,4,8) = 2^512 + 3*2^256 + 2^128",
        &mut failed,
    );
    check(
        cmp(&mul(&zb, &zb), &mul(&from_u64(2), &zdb)) == Ordering::Greater,
        "Z(4,8,4,8)^2 > 2 Z(8,8,4,8)",
        &mut failed,
    );
    check(
        pure_ord(&z_a, &z_da, &zb, &zdb, 2, 4) == Ordering::Greater,
        "same trace breaks the factor 2 from side 2 to side 4",
        &mut failed,
    );

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
        println!("failures {failed}");
    }
}
