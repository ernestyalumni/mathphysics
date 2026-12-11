// The family Z = R^V + K^{x_1+x_2+x_3+x_4}.
// If K >= R^{2 t^3}, the seed cost exceeds log 2.
// If R >= 2 and K <= R^{2 t^3} - 1, the pure factor holds on boxes
// whose four sides are at least 2t, for every longer transverse side.
// The boundary K = R^{2 t^3} can still decrease on one long step, so
// decrease does not characterize the cut. A pure volume returns Equal.
// The pure face sum returns Greater. Neither lock is in this family.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_sumexp.rs
//        -o build/pure_factor_sumexp
//   nice -n 19 build/pure_factor_sumexp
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

fn z_sumexp(r: u32, k: u32, x: [u32; 4]) -> Big {
    let s = x[0].checked_add(x[1]).unwrap().checked_add(x[2]).unwrap().checked_add(x[3]).unwrap();
    add(&pow_u(r, vol(x)), &pow_u(k, s))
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

fn factor_sum(r: u32, k: u32, x: [u32; 4], idx: usize, ell: u32) -> Ordering {
    let l = x[idx];
    let y = put_side(x, idx, ell);
    pure_cmp(
        &z_sumexp(r, k, x),
        &z_sumexp(r, k, doubled(x)),
        &z_sumexp(r, k, y),
        &z_sumexp(r, k, doubled(y)),
        l,
        ell,
    )
}

fn mono_sum(r: u32, k: u32, x: [u32; 4], idx: usize, ell: u32) -> Ordering {
    let y = put_side(x, idx, ell);
    mono_cmp(
        &z_sumexp(r, k, x),
        &z_sumexp(r, k, doubled(x)),
        &z_sumexp(r, k, y),
        &z_sumexp(r, k, doubled(y)),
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
    check(8_191 * 100 > 4_097 * 199, "8191/4097 > 199/100", &mut failed);
    check(64 > 4, "2^6 = 64 > 4, so M^6 - 4 > 0 at M=2", &mut failed);
    check(
        129u128 * 4_097 < 8_191u128 * 4_096,
        "129/4096 < 8191/4097",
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

    // Large half at the cut: R=2, K=4, t=1. Seed (1,2,2,2).
    let z4s = z_sumexp(2, 4, [1, 2, 2, 2]);
    let z4d = z_sumexp(2, 4, [2, 2, 2, 2]);
    check(z4s.d == vec![16_640], "R=2 K=4 seed value 16640", &mut failed);
    check(z4d.d == vec![131_072], "R=2 K=4 doubled value 131072", &mut failed);
    check(
        256 + 16_384 == 16_640,
        "16640 = 2^8 + 4^7",
        &mut failed,
    );
    check(
        65_536 + 65_536 == 131_072,
        "131072 = 2^16 + 4^8",
        &mut failed,
    );
    check(
        sq_gt_twice(&z4s, &z4d),
        "R=2 K=4: seed cost above log 2",
        &mut failed,
    );
    check(
        !inside_81(&z4s, &z4d),
        "R=2 K=4 misses 80 Z^2 < 81 Z_d",
        &mut failed,
    );
    check(
        mono_sum(2, 4, [2, 2, 2, 2], 2, 3) == Ordering::Less,
        "R=2 K=4 still decreases from side 2 to 3 on (2,2,2,2)",
        &mut failed,
    );

    // Converse: decreasing half, seed cost above log 2. R=2, K=3, t=1.
    let z3s = z_sumexp(2, 3, [1, 2, 2, 2]);
    let z3d = z_sumexp(2, 3, [2, 2, 2, 2]);
    check(z3s.d == vec![2_443], "R=2 K=3 seed value 2443", &mut failed);
    check(z3d.d == vec![72_097], "R=2 K=3 doubled value 72097", &mut failed);
    check(2_443u128 * 2_443 == 5_968_249, "2443^2 = 5968249", &mut failed);
    check(2 * 72_097 == 144_194, "2*72097 = 144194", &mut failed);
    check(
        sq_gt_twice(&z3s, &z3d),
        "R=2 K=3: seed cost above log 2",
        &mut failed,
    );
    check(
        !inside_81(&z3s, &z3d),
        "R=2 K=3 misses 80 Z^2 < 81 Z_d",
        &mut failed,
    );
    check(
        factor_sum(2, 3, [2, 2, 2, 2], 2, 3) == Ordering::Less,
        "R=2 K=3 factor 3/2 on (2,2,2,2)",
        &mut failed,
    );
    check(
        factor_sum(2, 3, [2, 2, 2, 2], 2, 4) == Ordering::Less,
        "R=2 K=3 factor 2 on (2,2,2,2), past one doubling",
        &mut failed,
    );
    check(
        factor_sum(2, 3, [2, 4, 2, 4], 2, 6) == Ordering::Less,
        "R=2 K=3 factor on (2,4,2,4) from 2 to 6",
        &mut failed,
    );

    // Below log 2 is not below 1/80. R=3, K=2, t=1. Not charged against the screen.
    let z32s = z_sumexp(3, 2, [1, 2, 2, 2]);
    let z32d = z_sumexp(3, 2, [2, 2, 2, 2]);
    check(z32s.d == vec![6_689], "R=3 K=2 seed value 6689", &mut failed);
    check(
        z32d.d == vec![43_046_977],
        "R=3 K=2 doubled value 43046977",
        &mut failed,
    );
    check(
        !sq_gt_twice(&z32s, &z32d),
        "R=3 K=2: seed cost below log 2",
        &mut failed,
    );
    check(
        !inside_81(&z32s, &z32d),
        "R=3 K=2 misses 80 Z^2 < 81 Z_d",
        &mut failed,
    );

    // A point of the decreasing half under the screen. R=4, K=2, t=1.
    let z42s = z_sumexp(4, 2, [1, 2, 2, 2]);
    let z42d = z_sumexp(4, 2, [2, 2, 2, 2]);
    check(z42s.d == vec![65_664], "R=4 K=2 seed value 65664", &mut failed);
    check(
        z42d.d == vec![4_294_967_552],
        "R=4 K=2 doubled value 4294967552",
        &mut failed,
    );
    check(
        inside_81(&z42s, &z42d),
        "R=4 K=2: 80 Z^2 < 81 Z_d",
        &mut failed,
    );
    check(
        !sq_gt_twice(&z42s, &z42d),
        "R=4 K=2: seed cost below log 2",
        &mut failed,
    );
    check(
        factor_sum(4, 2, [2, 2, 2, 2], 2, 3) == Ordering::Less,
        "R=4 K=2 factor 3/2 on (2,2,2,2)",
        &mut failed,
    );
    check(
        factor_sum(4, 2, [2, 2, 2, 2], 2, 4) == Ordering::Less,
        "R=4 K=2 factor 2 on (2,2,2,2)",
        &mut failed,
    );
    check(
        mono_sum(4, 2, [2, 4, 2, 4], 3, 5) == Ordering::Less,
        "R=4 K=2 decreases on side 4 of (2,4,2,4)",
        &mut failed,
    );

    // Second scale. R=2, K=2, t=2 lies under the cut 2^{16} and under the screen.
    let z22s = z_sumexp(2, 2, [2, 4, 4, 4]);
    let z22d = z_sumexp(2, 2, [4, 4, 4, 4]);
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
        factor_sum(2, 2, [4, 4, 4, 4], 2, 5) == Ordering::Less,
        "R=2 K=2 t=2 factor 5/4 on (4,4,4,4)",
        &mut failed,
    );
    check(
        factor_sum(2, 2, [4, 4, 4, 4], 2, 8) == Ordering::Less,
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
