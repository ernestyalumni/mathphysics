// The family Z = R^V + sum_i K^{x_i}.
// If K >= R^{4 t^3}, the seed cost exceeds log 2.
// If R >= 2 and K <= R^{4 t^3} - 1, the pure factor holds on boxes
// whose four sides are at least 2t, for every longer transverse side.
// The boundary K = R^{4 t^3} can still decrease on one long step, so
// decrease does not characterize the cut. A pure volume returns Equal.
// The pure face sum returns Greater. Neither lock is in this family.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_singles.rs
//        -o build/pure_factor_singles
//   nice -n 19 build/pure_factor_singles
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

fn pow_big(base: &Big, exp: u32) -> Big {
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

fn pow_u(base: u32, exp: u32) -> Big {
    if exp == 0 {
        return from_u64(1);
    }
    pow_big(&from_u64(u64::from(base)), exp)
}

fn vol(x: [u32; 4]) -> u32 {
    x[0].checked_mul(x[1])
        .unwrap()
        .checked_mul(x[2])
        .unwrap()
        .checked_mul(x[3])
        .unwrap()
}

fn z_singles(r: u32, k: u32, x: [u32; 4]) -> Big {
    let mut z = pow_u(r, vol(x));
    for side in x {
        z = add(&z, &pow_u(k, side));
    }
    z
}

fn z_volume(r: u32, x: [u32; 4]) -> Big {
    pow_u(r, vol(x))
}

fn z_faces(k: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    let mut z = zero();
    for side in x {
        z = add(&z, &pow_u(k, v / side));
    }
    z
}

fn doubled(x: [u32; 4]) -> [u32; 4] {
    let mut y = x;
    y[0] = y[0].checked_mul(2).unwrap();
    y
}

fn put_side(x: [u32; 4], idx: usize, val: u32) -> [u32; 4] {
    let mut y = x;
    y[idx] = val;
    y
}

fn pure_cmp(z_l: &Big, z_dl: &Big, z_ell: &Big, z_dell: &Big, l: u32, ell: u32) -> Ordering {
    let left = mul(&pow_big(z_ell, 2 * l), &pow_big(z_dl, ell));
    let right = mul(&pow_big(z_dell, l), &pow_big(z_l, 2 * ell));
    cmp(&left, &right)
}

fn mono_cmp(z_l: &Big, z_dl: &Big, z_ell: &Big, z_dell: &Big) -> Ordering {
    let left = mul(&pow_big(z_ell, 2), z_dl);
    let right = mul(&pow_big(z_l, 2), z_dell);
    cmp(&left, &right)
}

fn factor_singles(r: u32, k: u32, x: [u32; 4], idx: usize, ell: u32) -> Ordering {
    let l = x[idx];
    let y = put_side(x, idx, ell);
    pure_cmp(
        &z_singles(r, k, x),
        &z_singles(r, k, doubled(x)),
        &z_singles(r, k, y),
        &z_singles(r, k, doubled(y)),
        l,
        ell,
    )
}

fn mono_singles(r: u32, k: u32, x: [u32; 4], idx: usize, ell: u32) -> Ordering {
    let y = put_side(x, idx, ell);
    mono_cmp(
        &z_singles(r, k, x),
        &z_singles(r, k, doubled(x)),
        &z_singles(r, k, y),
        &z_singles(r, k, doubled(y)),
    )
}

fn sq_gt_twice(z_s: &Big, z_d: &Big) -> bool {
    cmp(&mul(z_s, z_s), &mul(&from_u64(2), z_d)) == Ordering::Greater
}

fn inside_81(z_s: &Big, z_d: &Big) -> bool {
    cmp(
        &mul(&from_u64(80), &mul(z_s, z_s)),
        &mul(&from_u64(81), z_d),
    ) == Ordering::Less
}

fn main() {
    let mut failed = 0u32;

    // Rational bounds in the decreasing half. The cross product is strict.
    check(511 * 64 == 32_704, "511*64 = 32704", &mut failed);
    check(7 * 4 > 8, "7*4 > 8, so S(7S-8) > 0 at S=4", &mut failed);
    check(14 * 4 > 8, "14*4 > 8, so 16 S^2 > 2 S^2 + 8 S at S=4", &mut failed);
    check(
        4 * (7 * 4 - 8) == 80,
        "S(7S-8) >= 80 at S=4",
        &mut failed,
    );
    check(
        32_704u64 * 10 > 16_385 * 19,
        "32704/16385 > 19/10",
        &mut failed,
    );
    check(
        2_049u128 * 16_385 < 32_704u128 * 16_384,
        "2049/16384 < 32704/16385",
        &mut failed,
    );

    // Direction locks, before any Less row of this family.
    let vol_l = z_volume(2, [2, 2, 2, 2]);
    let vol_dl = z_volume(2, [4, 2, 2, 2]);
    let vol_ell = z_volume(2, [2, 2, 3, 2]);
    let vol_dell = z_volume(2, [4, 2, 3, 2]);
    check(
        pure_cmp(&vol_l, &vol_dl, &vol_ell, &vol_dell, 2, 3) == Ordering::Equal,
        "lock: pure volume returns Equal",
        &mut failed,
    );
    let face_l = z_faces(2, [4, 8, 2, 8]);
    let face_dl = z_faces(2, [8, 8, 2, 8]);
    let face_ell = z_faces(2, [4, 8, 3, 8]);
    let face_dell = z_faces(2, [8, 8, 3, 8]);
    check(
        pure_cmp(&face_l, &face_dl, &face_ell, &face_dell, 2, 3) == Ordering::Greater,
        "lock: pure face sum returns Greater at (4,8,3,8)",
        &mut failed,
    );

    // Large half at the cut: R=2, K=16, t=1. Seed (1,2,2,2).
    check(pow_u(2, 8).d == vec![256], "2^8 = 256", &mut failed);
    check(pow_u(2, 16).d == vec![65_536], "2^16 = 65536", &mut failed);
    let z16s = z_singles(2, 16, [1, 2, 2, 2]);
    let z16d = z_singles(2, 16, [2, 2, 2, 2]);
    check(z16s.d == vec![1_040], "R=2 K=16 seed value 1040", &mut failed);
    check(z16d.d == vec![66_560], "R=2 K=16 doubled value 66560", &mut failed);
    check(
        1_040u128 * 1_040 == 1_081_600,
        "1040^2 = 1081600",
        &mut failed,
    );
    check(2 * 66_560 == 133_120, "2*66560 = 133120", &mut failed);
    check(
        sq_gt_twice(&z16s, &z16d),
        "R=2 K=16: seed cost above log 2",
        &mut failed,
    );
    check(
        !inside_81(&z16s, &z16d),
        "R=2 K=16 misses 80 Z^2 < 81 Z_d",
        &mut failed,
    );
    // The cut does not characterize decrease. This step is not the theorem.
    check(
        mono_singles(2, 16, [2, 2, 2, 2], 2, 3) == Ordering::Less,
        "R=2 K=16 still decreases from side 2 to 3 on (2,2,2,2)",
        &mut failed,
    );

    // Converse: decreasing half, seed cost above log 2. R=2, K=15, t=1.
    let z15s = z_singles(2, 15, [1, 2, 2, 2]);
    let z15d = z_singles(2, 15, [2, 2, 2, 2]);
    check(z15s.d == vec![946], "R=2 K=15 seed value 946", &mut failed);
    check(z15d.d == vec![66_436], "R=2 K=15 doubled value 66436", &mut failed);
    check(946u128 * 946 == 894_916, "946^2 = 894916", &mut failed);
    check(2 * 66_436 == 132_872, "2*66436 = 132872", &mut failed);
    check(
        sq_gt_twice(&z15s, &z15d),
        "R=2 K=15: seed cost above log 2",
        &mut failed,
    );
    check(
        !inside_81(&z15s, &z15d),
        "R=2 K=15 misses 80 Z^2 < 81 Z_d",
        &mut failed,
    );
    check(
        mono_singles(2, 15, [2, 2, 2, 2], 2, 3) == Ordering::Less,
        "R=2 K=15 decreases from side 2 to 3 on (2,2,2,2)",
        &mut failed,
    );
    check(
        factor_singles(2, 15, [2, 2, 2, 2], 2, 3) == Ordering::Less,
        "R=2 K=15 factor 3/2 on (2,2,2,2)",
        &mut failed,
    );
    check(
        factor_singles(2, 15, [2, 2, 2, 2], 2, 4) == Ordering::Less,
        "R=2 K=15 factor 2 on (2,2,2,2), past one doubling",
        &mut failed,
    );
    check(
        factor_singles(2, 15, [2, 2, 2, 4], 1, 5) == Ordering::Less,
        "R=2 K=15 factor on side 2 of (2,2,2,4)",
        &mut failed,
    );
    check(
        factor_singles(2, 15, [2, 4, 2, 4], 2, 6) == Ordering::Less,
        "R=2 K=15 factor on (2,4,2,4) from 2 to 6",
        &mut failed,
    );

    // A point of the decreasing half under the screen. R=3, K=2, t=1.
    check(pow_u(3, 8).d == vec![6_561], "3^8 = 6561", &mut failed);
    check(
        pow_u(3, 16).d == vec![43_046_721],
        "3^16 = 43046721",
        &mut failed,
    );
    let z32s = z_singles(3, 2, [1, 2, 2, 2]);
    let z32d = z_singles(3, 2, [2, 2, 2, 2]);
    check(z32s.d == vec![6_575], "R=3 K=2 seed value 6575", &mut failed);
    check(
        z32d.d == vec![43_046_737],
        "R=3 K=2 doubled value 43046737",
        &mut failed,
    );
    check(
        6_561 + 2 + 3 * 4 == 6_575,
        "6575 = 3^8 + 2 + 3*4",
        &mut failed,
    );
    check(
        43_046_721 + 4 * 4 == 43_046_737,
        "43046737 = 3^16 + 4*4",
        &mut failed,
    );
    check(
        inside_81(&z32s, &z32d),
        "R=3 K=2: 80 Z^2 < 81 Z_d",
        &mut failed,
    );
    check(
        !sq_gt_twice(&z32s, &z32d),
        "R=3 K=2: seed cost below log 2",
        &mut failed,
    );
    check(
        6_561 > 2 + 3 * 4,
        "R=3 K=2: volume term exceeds the four singles on the seed",
        &mut failed,
    );
    check(
        factor_singles(3, 2, [2, 2, 2, 2], 2, 3) == Ordering::Less,
        "R=3 K=2 factor 3/2 on (2,2,2,2)",
        &mut failed,
    );
    check(
        factor_singles(3, 2, [2, 2, 2, 2], 2, 4) == Ordering::Less,
        "R=3 K=2 factor 2 on (2,2,2,2)",
        &mut failed,
    );
    check(
        mono_singles(3, 2, [2, 4, 2, 4], 3, 5) == Ordering::Less,
        "R=3 K=2 decreases on side 4 of (2,4,2,4)",
        &mut failed,
    );

    // Second scale. R=2, K=2, t=2 lies under the cut 2^{32} and under the screen.
    let z22s = z_singles(2, 2, [2, 4, 4, 4]);
    let z22d = z_singles(2, 2, [4, 4, 4, 4]);
    check(
        inside_81(&z22s, &z22d),
        "R=2 K=2 t=2: 80 Z^2 < 81 Z_d",
        &mut failed,
    );
    check(
        !sq_gt_twice(&z22s, &z22d),
        "R=2 K=2 t=2: seed cost below log 2",
        &mut failed,
    );
    check(
        factor_singles(2, 2, [4, 4, 4, 4], 2, 5) == Ordering::Less,
        "R=2 K=2 t=2 factor 5/4 on (4,4,4,4)",
        &mut failed,
    );
    check(
        factor_singles(2, 2, [4, 4, 4, 4], 2, 8) == Ordering::Less,
        "R=2 K=2 t=2 factor 2 on (4,4,4,4)",
        &mut failed,
    );

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
        std::process::exit(1);
    }
}
