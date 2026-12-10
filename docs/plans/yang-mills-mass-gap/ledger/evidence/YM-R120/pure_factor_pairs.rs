// The family Z = R^V + sum_{i<j} K^{x_i x_j}, with integers R >= 1, K >= 2, t >= 1.
// For K at least R^{2 t^2} the seed cost exceeds log 2. For R at least 2 and
// K at most R^{2 t^2} - 1, the doubling cost is strictly decreasing in each
// transverse side on every box of sides at least 2t, so the factor ell/L holds.
// The sample below is not the range of that argument. R = 0 is not used.
// The gas and the pure four-power sum are direction locks, not this family.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_pairs.rs
//        -o build/pure_factor_pairs
//   nice -n 19 build/pure_factor_pairs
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
    x[0].saturating_mul(x[1]).saturating_mul(x[2]).saturating_mul(x[3])
}

fn z_powers(r: u32, k: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    let mut z = if r == 0 { zero() } else { pow_u(r, v) };
    for i in 0..4 {
        z = add(&z, &pow_u(k, v / x[i]));
    }
    z
}

fn z_pairs(r: u32, k: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    let mut z = pow_u(r, v);
    for i in 0..4 {
        for j in (i + 1)..4 {
            z = add(&z, &pow_u(k, x[i] * x[j]));
        }
    }
    z
}

fn z_gas(m: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    let mut z = from_u64(1);
    for i in 0..4 {
        let base = add(&pow_u(m, x[i]), &from_u64(1));
        z = mul(&z, &pow_big(&base, v / x[i]));
    }
    z
}

fn ipow_fit(base: u32, exp: u32) -> Option<u64> {
    let mut a: u64 = 1;
    for _ in 0..exp {
        a = a.checked_mul(u64::from(base))?;
    }
    Some(a)
}

fn sq_gt_twice(z_s: &Big, z_d: &Big) -> bool {
    cmp(&mul(z_s, z_s), &mul(&from_u64(2), z_d)) == Ordering::Greater
}

fn above_161(z_s: &Big, z_d: &Big) -> bool {
    // 159 Z_s^2 > 161 Z_d means Z_s^2 / Z_d > 161/159.
    cmp(&mul(&from_u64(159), &mul(z_s, z_s)), &mul(&from_u64(161), z_d)) == Ordering::Greater
}

fn screen_81(z_s: &Big, z_d: &Big) -> bool {
    cmp(&mul(&from_u64(80), &mul(z_s, z_s)), &mul(&from_u64(81), z_d)) == Ordering::Less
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

fn put_side(x: [u32; 4], idx: usize, val: u32) -> [u32; 4] {
    let mut y = x;
    y[idx] = val;
    y
}

fn double_side0(x: [u32; 4]) -> [u32; 4] {
    let mut y = x;
    y[0] *= 2;
    y
}

fn proof_integers(failed: &mut u32) {
    check(3 * 16 - 16 * 4 + 16 == 0, "(3m-4)(m-4) = 0 at m=4", failed);
    check(16 * 3 == 3 * 16, "16(m-1) = 3 m^2 at m=4", failed);
    check(16 * 4 < 3 * 25, "16(m-1) < 3 m^2 at m=5", failed);
    check(16 * 7 < 3 * 64, "16(m-1) < 3 m^2 at m=8", failed);
    check(16 * 15 < 3 * 256, "16(m-1) < 3 m^2 at m=16", failed);
    check(ipow_fit(3, 4) == Some(81), "3^4 = 81", failed);
    check(ipow_fit(2, 16) == Some(65536), "2^16 = 65536", failed);
    check(6 * 81 == 486, "six pair weights: 6*81 = 486", failed);
    check(486 < 512, "486/65536 < 512/65536 = 1/128", failed);
    // 512/65536 = 1/128. 486 < 512 gives Sigma < 1/128. The note uses 243 < 256
    // after cancelling a factor 2: 486/65536 = 243/32768 and 1/128 = 256/32768.
    check(243 < 256, "243/32768 < 1/128", failed);
    check(82 == 2 * 41 && 65536 == 2 * 32768, "82/65536 = 41/32768", failed);
    check(41 * 243 == 9963, "41*243 = 9963", failed);
    check(9 * 257 == 2313, "9*257 = 2313", failed);
    check(256 * 128 == 32768, "256*128 = 32768", failed);
    let m: u128 = 32768;
    let left = 2313u128 * (m * m + 9963);
    let right = 65495u128 * m * m;
    check(left < right, "2313/32768 < 65495*32768/(32768^2+9963)", failed);
    check(7 * 16 - 12 == 100, "7*16 - 12 = 100", failed);
    check(16 * 100 > 0, "P(7P-12) > 0 at P=16", failed);
    // e^{1/80} < 1 + 1/80 + 1/12720 = 161/159, from the series bound in the note.
    check(80 * 159 == 12720, "80*159 = 12720", failed);
    check(6400 * 159 == 80 * 12720, "y^2/(2-y) = 1/12720 at y=1/80", failed);
    check(12720 + 159 + 1 == 12880, "1 + 1/80 + 1/12720 = 12880/12720", failed);
    check(12880 / 80 == 161 && 12720 / 80 == 159, "12880/12720 = 161/159", failed);
    check(6 > 4, "3! > 2^2, so the geometric majorant is strict", failed);
    for k in 1u32..=8 {
        let mut fact: u64 = 1;
        for i in 1..=k {
            fact *= u64::from(i);
        }
        let bound = 1u64 << (k - 1);
        check(fact >= bound, &format!("{k}! >= 2^{}", k - 1), failed);
    }
}

fn hand_values(failed: &mut u32) {
    let z_s = z_pairs(2, 2, [1, 2, 2, 2]);
    let z_d = z_pairs(2, 2, [2, 2, 2, 2]);
    check(cmp(&z_s, &from_u64(316)) == Ordering::Equal, "Z(1,2,2,2) = 316 at R=2 K=2", failed);
    check(cmp(&z_d, &from_u64(65632)) == Ordering::Equal, "Z(2,2,2,2) = 65632 at R=2 K=2", failed);
    check(!sq_gt_twice(&z_s, &z_d), "R=2 K=2 t=1 has kappa < log 2", failed);
    check(above_161(&z_s, &z_d), "R=2 K=2 t=1 has Z^2/Z_d > 161/159", failed);

    let z_s3 = z_pairs(2, 3, [1, 2, 2, 2]);
    let z_d3 = z_pairs(2, 3, [2, 2, 2, 2]);
    check(cmp(&z_s3, &from_u64(526)) == Ordering::Equal, "Z(1,2,2,2) = 526 at R=2 K=3", failed);
    check(cmp(&z_d3, &from_u64(66022)) == Ordering::Equal, "Z(2,2,2,2) = 66022 at R=2 K=3", failed);
    check(sq_gt_twice(&z_s3, &z_d3), "R=2 K=3 t=1 has kappa > log 2", failed);

    let z_s4 = z_pairs(2, 4, [1, 2, 2, 2]);
    let z_d4 = z_pairs(2, 4, [2, 2, 2, 2]);
    check(cmp(&z_s4, &from_u64(1072)) == Ordering::Equal, "Z(1,2,2,2) = 1072 at R=2 K=4", failed);
    check(cmp(&z_d4, &from_u64(67072)) == Ordering::Equal, "Z(2,2,2,2) = 67072 at R=2 K=4", failed);
    check(sq_gt_twice(&z_s4, &z_d4), "R=2 K=4 t=1 has kappa > log 2", failed);
}

fn direction_locks(failed: &mut u32) {
    let x = [4u32, 8, 2, 8];
    let y = put_side(x, 2, 3);
    let order = pure_cmp(&z_powers(0, 2, x), &z_powers(0, 2, double_side0(x)), &z_powers(0, 2, y), &z_powers(0, 2, double_side0(y)), 2, 3);
    check(order == Ordering::Greater, "pure sum K=2 breaks ell/L at (4,8,3,8)", failed);

    let g0 = [2u32, 2, 2, 3];
    let g1 = put_side(g0, 3, 4);
    let gas = pure_cmp(&z_gas(2, g0), &z_gas(2, double_side0(g0)), &z_gas(2, g1), &z_gas(2, double_side0(g1)), 3, 4);
    check(gas == Ordering::Equal, "gas at M=2 meets ell/L on (2,2,2,3) to (2,2,2,4)", failed);

    let p0 = [2u32, 2, 2, 2];
    let p1 = put_side(p0, 1, 3);
    let pow_order = pure_cmp(
        &z_powers(4, 2, p0),
        &z_powers(4, 2, double_side0(p0)),
        &z_powers(4, 2, p1),
        &z_powers(4, 2, double_side0(p1)),
        2,
        3,
    );
    check(pow_order == Ordering::Less, "power sum R=4 K=2 decreases on (2,3,2,2)", failed);
}

fn scan_one(r: u32, k: u32, t: u32, cap: u64, failed: &mut u32) -> (u32, u32) {
    let m = ipow_fit(r, 2 * t * t).expect("threshold fits");
    let safe = r >= 2 && u64::from(k) + 1 <= m;
    let unsafe_side = u64::from(k) >= m;
    check(safe != unsafe_side, &format!("split covers R={r} K={k} t={t}"), failed);

    let seed = [t, 2 * t, 2 * t, 2 * t];
    let cube = [2 * t, 2 * t, 2 * t, 2 * t];
    let z_s = z_pairs(r, k, seed);
    let z_d = z_pairs(r, k, cube);
    let gt_log2 = sq_gt_twice(&z_s, &z_d);
    if unsafe_side {
        check(gt_log2, &format!("kappa>log2 R={r} K={k} t={t}"), failed);
    }

    let mut boxes = 0u32;
    let mut breaks = 0u32;
    if safe {
        let lo = 2 * t;
        let hi = lo + 4;
        for a in lo..=hi {
            for b in lo..=hi {
                for c in lo..=hi {
                    for d in lo..=hi {
                        let x = [a, b, c, d];
                        let v = u64::from(a) * u64::from(b) * u64::from(c) * u64::from(d);
                        if v > cap {
                            continue;
                        }
                        let zx = z_pairs(r, k, x);
                        let zdx = z_pairs(r, k, double_side0(x));
                        for idx in 1..4 {
                            let side = x[idx];
                            let mut ells = vec![side + 1];
                            if 2 * side != side + 1 {
                                ells.push(2 * side);
                            }
                            for ell in ells {
                                let yv = v / u64::from(side) * u64::from(ell);
                                if yv > cap {
                                    continue;
                                }
                                let y = put_side(x, idx, ell);
                                let zy = z_pairs(r, k, y);
                                let zdy = z_pairs(r, k, double_side0(y));
                                let order = pure_cmp(&zx, &zdx, &zy, &zdy, side, ell);
                                boxes += 1;
                                if order != Ordering::Less {
                                    breaks += 1;
                                    println!("BREAK R={r} K={k} t={t} x={a},{b},{c},{d} idx={idx} ell={ell} pure={order:?}");
                                }
                                if ell == side + 1 {
                                    let mono = mono_cmp(&zx, &zdx, &zy, &zdy);
                                    if mono != Ordering::Less {
                                        breaks += 1;
                                        println!("BREAK-MONO R={r} K={k} t={t} x={a},{b},{c},{d} idx={idx} pure={mono:?}");
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        check(breaks == 0, &format!("no safe break R={r} K={k} t={t}"), failed);
    }
    println!(
        "pairs R={r} K={k} t={t} safe={safe} kappa_gt_log2={gt_log2} above_161={} screen_81={} boxes={boxes} breaks={breaks}",
        above_161(&z_s, &z_d),
        screen_81(&z_s, &z_d)
    );
    (boxes, breaks)
}

fn main() {
    let mut failed = 0u32;
    proof_integers(&mut failed);
    hand_values(&mut failed);
    direction_locks(&mut failed);

    let params: [(u32, u32, u32); 16] = [
        (1, 2, 1),
        (1, 3, 1),
        (2, 2, 1),
        (2, 3, 1),
        (2, 4, 1),
        (2, 5, 1),
        (3, 2, 1),
        (3, 8, 1),
        (3, 9, 1),
        (4, 2, 1),
        (4, 15, 1),
        (4, 16, 1),
        (5, 2, 1),
        (5, 24, 1),
        (6, 2, 1),
        (2, 2, 2),
    ];
    let mut safe_boxes = 0u32;
    let mut safe_breaks = 0u32;
    for (r, k, t) in params {
        let cap = if t == 1 { 400 } else { 625 };
        let (boxes, breaks) = scan_one(r, k, t, cap, &mut failed);
        safe_boxes += boxes;
        safe_breaks += breaks;
    }
    check(safe_breaks == 0, "no safe pair box breaks the factor on the sample", &mut failed);
    println!("pair-sample safe_boxes={safe_boxes} safe_breaks={safe_breaks}");
    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
    }
}
