// The family Z = R^V + sum_i K^{V/x_i}, with positive integers R and K.
// For K at least R^t the seed cost exceeds log 2. For R at least 2 and
// K at most R^t - 1, every sampled box of sides at least 2t has a
// strictly smaller doubling cost when one transverse side grows, and the
// factor ell/L holds. R = 0 is the pure sum, used only as a direction lock.
// The pair and triple families are a sample, not a proof.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_family.rs
//        -o build/pure_factor_family
//   nice -n 19 build/pure_factor_family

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
// The power-sum family below this line. Appended to the bigint helpers.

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

fn z_triples(r: u32, b: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    let mut e = 0u32;
    for i in 0..4 {
        e += v / x[i];
    }
    add(&pow_u(r, v), &pow_u(b, e))
}

fn ipow_fit(base: u32, exp: u32) -> u64 {
    let mut a: u64 = 1;
    for _ in 0..exp {
        a = a.saturating_mul(u64::from(base));
    }
    a
}

fn sq_gt_twice(z_s: &Big, z_d: &Big) -> bool {
    let left = mul(z_s, z_s);
    let right = mul(&from_u64(2), z_d);
    cmp(&left, &right) == Ordering::Greater
}

fn inside_seed_81(z_s: &Big, z_d: &Big) -> bool {
    let left = mul(&from_u64(80), &mul(z_s, z_s));
    let right = mul(&from_u64(81), z_d);
    cmp(&left, &right) == Ordering::Less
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

fn double_side1(x: [u32; 4]) -> [u32; 4] {
    let mut y = x;
    y[0] *= 2;
    y
}

struct Hit {
    safe_boxes: u32,
    safe_fail: u32,
    unsafe_seed: u32,
    unsafe_not: u32,
}

fn test_power_box(
    r: u32,
    k: u32,
    x: [u32; 4],
    idx: usize,
    ell: u32,
    safe: bool,
    hit: &mut Hit,
    failed: &mut u32,
) {
    if !safe {
        return;
    }
    let l = x[idx];
    if ell <= l || vol(x) > 1024 || vol(put_side(x, idx, ell)) > 1024 {
        return;
    }
    if x.iter().any(|&s| s == 0) {
        return;
    }
    let z_l = z_powers(r, k, x);
    let z_dl = z_powers(r, k, double_side1(x));
    let y = put_side(x, idx, ell);
    let z_ell = z_powers(r, k, y);
    let z_dell = z_powers(r, k, double_side1(y));
    let pure = pure_cmp(&z_l, &z_dl, &z_ell, &z_dell, l, ell);
    let mono = if ell == l + 1 {
        Some(mono_cmp(&z_l, &z_dl, &z_ell, &z_dell))
    } else {
        None
    };
    if safe {
        hit.safe_boxes += 1;
        let pure_ok = pure == Ordering::Less;
        let mono_ok = mono.map(|o| o == Ordering::Less).unwrap_or(true);
        if pure_ok && mono_ok {
            return;
        }
        hit.safe_fail += 1;
        *failed += 1;
        println!(
            "FAIL safe pure/mono R={r} K={k} x={x:?} side={idx} ell={ell} pure={pure:?} mono={mono:?}"
        );
    }
}

fn scan_powers(failed: &mut u32) -> Hit {
    let mut hit = Hit {
        safe_boxes: 0,
        safe_fail: 0,
        unsafe_seed: 0,
        unsafe_not: 0,
    };
    let params: [(u32, u32, u32); 26] = [
        (1, 2, 1),
        (1, 3, 1),
        (1, 2, 2),
        (2, 2, 1),
        (2, 3, 1),
        (2, 4, 1),
        (2, 2, 2),
        (2, 3, 2),
        (2, 4, 2),
        (2, 5, 2),
        (3, 2, 1),
        (3, 3, 1),
        (3, 4, 1),
        (3, 2, 2),
        (3, 8, 2),
        (3, 9, 2),
        (4, 2, 1),
        (4, 3, 1),
        (4, 4, 1),
        (5, 2, 1),
        (5, 4, 1),
        (5, 5, 1),
        (8, 7, 1),
        (20, 19, 1),
        (2, 3, 3),
        (2, 8, 3),
    ];
    for (r, k, t) in params {
        let gate = ipow_fit(r, t);
        let safe = r >= 2 && u64::from(k) + 1 <= gate;
        let seed_x = [t, 2 * t, 2 * t, 2 * t];
        let seed_d = [2 * t, 2 * t, 2 * t, 2 * t];
        if vol(seed_x) > 4096 {
            println!("skip seed R={r} K={k} t={t}");
            continue;
        }
        let z_s = z_powers(r, k, seed_x);
        let z_d = z_powers(r, k, seed_d);
        let big = sq_gt_twice(&z_s, &z_d);
        let name = format!("kappa>log2 R={r} K={k} t={t} safe={safe}");
        if safe {
            let screen = inside_seed_81(&z_s, &z_d);
            println!("safe-screen R={r} K={k} t={t} inside_1/80={screen} kappa_gt_log2={big}");
        } else {
            check(big, &name, failed);
            if big {
                hit.unsafe_seed += 1;
            } else {
                hit.unsafe_not += 1;
                *failed += 1;
                println!("FAIL expected kappa>log2 but not R={r} K={k} t={t}");
            }
        }
        let min_side = 2 * t;
        let shapes: Vec<([u32; 4], usize, u32)> = vec![
            ([2 * t, 4 * t, 2 * t, 2 * t], 2, 2 * t + 1),
            ([2 * t, 4 * t, 2 * t, 2 * t], 2, 4 * t),
            ([2 * t, 4 * t, 2 * t, 4 * t], 2, 2 * t + 1),
            ([2 * t, 4 * t, 2 * t, 4 * t], 2, 4 * t),
            ([4 * t, 8 * t, 2 * t, 4 * t], 2, 2 * t + 1),
            ([2 * t, 2 * t, 2 * t, 2 * t], 2, 2 * t + 1),
            ([2 * t, 2 * t, 2 * t, 2 * t], 3, 2 * t + 1),
            ([2 * t, 3 * t, 2 * t, 2 * t], 2, 2 * t + 1),
            ([2 * t, 4 * t, 4 * t, 4 * t], 2, 4 * t + 1),
        ];
        for (x, idx, ell) in shapes {
            if x.iter().any(|&s| s < min_side) {
                continue;
            }
            test_power_box(r, k, x, idx, ell, safe, &mut hit, failed);
        }
        println!(
            "powers R={r} K={k} t={t} safe={safe} kappa_gt_log2={big} boxes_so_far={} fails={}",
            hit.safe_boxes, hit.safe_fail
        );
    }
    hit
}

fn scan_other<F>(label: &str, mut zeta: F, failed: &mut u32)
where
    F: FnMut(u32, u32, [u32; 4]) -> Big,
{
    let mut breaks = 0u32;
    let mut inside = 0u32;
    let mut tested = 0u32;
    let params: [(u32, u32, u32); 12] = [
        (2, 2, 1),
        (2, 3, 1),
        (2, 4, 1),
        (3, 2, 1),
        (3, 4, 1),
        (3, 8, 1),
        (4, 2, 1),
        (4, 3, 1),
        (5, 2, 1),
        (2, 2, 2),
        (2, 3, 2),
        (3, 2, 2),
    ];
    let shapes: [([u32; 4], usize, u32); 4] = [
        ([2, 4, 2, 4], 2, 3),
        ([2, 2, 2, 2], 2, 3),
        ([2, 4, 2, 2], 3, 3),
        ([4, 8, 2, 4], 2, 3),
    ];
    for (r, k, t) in params {
        let seed_x = [t, 2 * t, 2 * t, 2 * t];
        let seed_d = [2 * t, 2 * t, 2 * t, 2 * t];
        let z_s = zeta(r, k, seed_x);
        let z_d = zeta(r, k, seed_d);
        let seed_ok = inside_seed_81(&z_s, &z_d);
        if seed_ok {
            inside += 1;
        }
        if t != 1 {
            continue;
        }
        for (x, idx, ell) in shapes {
            if x.iter().any(|&s| s < 2 * t) {
                continue;
            }
            if vol(x) > 1024 || vol(put_side(x, idx, ell)) > 1024 {
                continue;
            }
            tested += 1;
            let l = x[idx];
            let z_l = zeta(r, k, x);
            let z_dl = zeta(r, k, double_side1(x));
            let y = put_side(x, idx, ell);
            let z_ell = zeta(r, k, y);
            let z_dell = zeta(r, k, double_side1(y));
            let pure = pure_cmp(&z_l, &z_dl, &z_ell, &z_dell, l, ell);
            if pure == Ordering::Greater && seed_ok {
                breaks += 1;
                *failed += 1;
                println!("FAIL {label} breaks inside seed R={r} K={k} x={x:?} ell={ell}");
            }
        }
    }
    println!("{label} inside_seed_params={inside} boxes={tested} breaks={breaks}");
    check(breaks == 0, &format!("{label} no seeded break on the sample"), failed);
}

fn main() {
    let mut failed = 0u32;
    check(81 * 81 == 6561, "9^4 = 6561", &mut failed);
    check(6561u64 * 6561 == 43_046_721, "9^8 = 43046721", &mut failed);
    check(1024u64 * 40_000 < 43_046_721, "1024/9^8 < 1/40000", &mut failed);
    check(16 * 400 < 6561, "(2/9)^4 < 1/400", &mut failed);
    check(ipow_fit(3, 8) == 6561, "3^8 = 6561", &mut failed);
    check(ipow_fit(2, 8) == 256, "2^8 = 256", &mut failed);
    check(256 > 10, "256/5 > 2", &mut failed);
    check(
        59_999u64 * 100 > 30_001 * 199,
        "59999/30001 > 1.99",
        &mut failed,
    );
    check(
        43_086_721u64 * 30_000 < 43_046_721 * 40_000,
        "1/3^16 + 1/40000 < 1/30000",
        &mut failed,
    );
    check(
        80_001u64 * 100 < 199 * 16_000_000,
        "(2+1/40000)/400 < 1.99",
        &mut failed,
    );
    for k in [2u32, 5, 8] {
        let left = (k + 1) * (k + 1);
        let right = 4 * k + (k - 1) * (k - 1);
        check(left == right, &format!("(K+1)^2 = 4K+(K-1)^2 at {k}"), &mut failed);
    }

    let z_l = z_powers(0, 2, [4, 8, 2, 8]);
    let z_dl = z_powers(0, 2, [8, 8, 2, 8]);
    let z_ell = z_powers(0, 2, [4, 8, 3, 8]);
    let z_dell = z_powers(0, 2, [8, 8, 3, 8]);
    let locked = pure_cmp(&z_l, &z_dl, &z_ell, &z_dell, 2, 3);
    check(
        locked == Ordering::Greater,
        "pure sum K=2 breaks ell/L at (4,8,3,8)",
        &mut failed,
    );

    let s_l = z_powers(2, 3, [1, 2, 2, 2]);
    let s_dl = z_powers(2, 3, [2, 2, 2, 2]);
    let s_ell = z_powers(2, 3, [1, 2, 2, 3]);
    let s_dell = z_powers(2, 3, [2, 2, 2, 3]);
    let short = pure_cmp(&s_l, &s_dl, &s_ell, &s_dell, 2, 3);
    check(
        short == Ordering::Greater,
        "R=2 K=3 breaks 3/2 at (1,2,2,3)",
        &mut failed,
    );

    let hit = scan_powers(&mut failed);
    check(hit.safe_fail == 0, "no safe power-sum failure", &mut failed);
    check(hit.safe_boxes > 0, "safe boxes were tested", &mut failed);
    check(hit.unsafe_not == 0, "every unsafe sample has kappa>log2", &mut failed);
    println!(
        "power-sum safe_boxes={} safe_fail={} unsafe_kappa={} unsafe_miss={}",
        hit.safe_boxes, hit.safe_fail, hit.unsafe_seed, hit.unsafe_not
    );

    scan_other("pairs", z_pairs, &mut failed);
    scan_other("triples", z_triples, &mut failed);

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
        println!("failures {failed}");
    }
}
