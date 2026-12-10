// The summed-triple family Z = R^V + K^{sum_i V/x_i}, integers R >= 1, K >= 2, t >= 1.
// If K^{20 t^3} >= R^{8 t^4}, the seed cost exceeds log 2.
// If K^{20 t^3} < R^{8 t^4}, the doubling cost is strictly decreasing in each
// transverse side on every box of sides at least 2t, so the factor ell/L holds.
// The scan is not the range of that argument.
// R = 0 is the pure triple term, a direction lock: the factor holds with equality,
// and the seed cost exceeds log 2. The pure four-power sum is the other lock.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_triples.rs
//        -o build/pure_factor_triples
//   nice -n 19 build/pure_factor_triples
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

fn pow_big(base: &Big, exp: u64) -> Big {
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

fn pow_u(base: u32, exp: u64) -> Big {
    if exp == 0 {
        return from_u64(1);
    }
    if base == 0 {
        return zero();
    }
    pow_big(&from_u64(u64::from(base)), exp)
}

fn vol(x: [u32; 4]) -> u64 {
    u64::from(x[0]) * u64::from(x[1]) * u64::from(x[2]) * u64::from(x[3])
}

fn triple_exp(x: [u32; 4]) -> u64 {
    let v = vol(x);
    let mut e = 0u64;
    for i in 0..4 {
        e += v / u64::from(x[i]);
    }
    e
}

fn z_triples(r: u32, k: u32, x: [u32; 4]) -> Big {
    let excited = pow_u(k, triple_exp(x));
    if r == 0 {
        excited
    } else {
        add(&pow_u(r, vol(x)), &excited)
    }
}

fn z_powers_pure(k: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    let mut z = zero();
    for i in 0..4 {
        z = add(&z, &pow_u(k, v / u64::from(x[i])));
    }
    z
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

fn above_161(z_s: &Big, z_d: &Big) -> bool {
    cmp(
        &mul(&from_u64(159), &mul(z_s, z_s)),
        &mul(&from_u64(161), z_d),
    ) == Ordering::Greater
}

fn pure_cmp(z_l: &Big, z_dl: &Big, z_ell: &Big, z_dell: &Big, l: u32, ell: u32) -> Ordering {
    let left = mul(&pow_big(z_ell, 2 * u64::from(l)), &pow_big(z_dl, u64::from(ell)));
    let right = mul(&pow_big(z_dell, u64::from(l)), &pow_big(z_l, 2 * u64::from(ell)));
    cmp(&left, &right)
}

fn mono_cmp(z_l: &Big, z_dl: &Big, z_ell: &Big, z_dell: &Big) -> Ordering {
    let left = mul(&mul(z_ell, z_ell), z_dl);
    let right = mul(&mul(z_l, z_l), z_dell);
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

fn rho_ord(r: u32, k: u32, t: u32) -> Ordering {
    let t3 = u64::from(t) * u64::from(t) * u64::from(t);
    let left = pow_u(k, 20 * t3);
    let right = pow_u(r, 8 * t3 * u64::from(t));
    cmp(&left, &right)
}

fn seed_pair(r: u32, k: u32, t: u32) -> (Big, Big) {
    let s = [t, 2 * t, 2 * t, 2 * t];
    let d = [2 * t, 2 * t, 2 * t, 2 * t];
    (z_triples(r, k, s), z_triples(r, k, d))
}

fn epsilon_def(t: i64, a: i64, c: i64, d: i64) -> i64 {
    2 * t * (a * (c + d) + c * d) - 5 * a * c * d
}

fn epsilon_exp(t: i64, p: i64, q: i64, rgt: i64) -> i64 {
    -16 * t * t * t
        - 12 * t * t * (p + q + rgt)
        - 8 * t * rgt * (p + q)
        - 8 * t * p * q
        - 5 * rgt * p * q
}

fn check_constants(failed: &mut u32) {
    check(8u64.pow(5) == 32_768, "8^5 = 32768", failed);
    check(1u64 << 15 == 32_768, "2^15 = 32768", failed);
    check(1u64 << 16 == 65_536, "2^16 = 65536", failed);
    check(32_768 < 65_536, "8^5 < 2^16", failed);
    check(64u64 * 256 == 16_384, "64*256 = 16384", failed);
    check(512 / 4 == 128, "1/4 = 128/512", failed);
    check(128 + 1 == 129, "129/512 = 1/4 + 1/512", failed);
    check(
        129u64 * 16_385 < 512 * 32_768,
        "129/512 < 32768/16385",
        failed,
    );
    check(80u64 * 159 == 12_720, "80*159 = 12720", failed);
    check(12_720 + 159 + 1 == 12_880, "1 + 1/80 + 1/12720 = 12880/12720", failed);
    check(
        12_880u64 * 159 == 12_720 * 161,
        "12880/12720 = 161/159",
        failed,
    );
    check(16u64 * 16 == 256, "Q=16 has Q^2 = 256", failed);
    check(256 > 2, "256 - 2 > 0", failed);
    check(80 > 2, "1/2 > 1/80", failed);

    let mut id_fail = 0u32;
    for t in 1..=4 {
        for p in 0..=5 {
            for q in 0..=5 {
                for rgt in 0..=5 {
                    let a = 2 * t + rgt;
                    let c = 2 * t + p;
                    let d = 2 * t + q;
                    if epsilon_def(t, a, c, d) != epsilon_exp(t, p, q, rgt) {
                        id_fail += 1;
                    }
                }
            }
        }
    }
    check(id_fail == 0, "epsilon expansion on t<=4 and shifts <=5", failed);
    println!("epsilon grid mismatches {id_fail}");
}

fn identity_n(q: u32, w: u64, failed: &mut u32) {
    let q_b = from_u64(u64::from(q));
    let w_b = from_u64(w);
    let q5 = pow_big(&q_b, 5);
    let q8 = pow_big(&q_b, 8);
    let q2 = pow_big(&q_b, 2);
    let z_s = add(&w_b, &q5);
    let z_d = add(&mul(&w_b, &w_b), &q8);
    let n = {
        let left = mul(&z_s, &z_s);
        let right = mul(&from_u64(2), &z_d);
        // N is positive in the cases we call, so left > right.
        cmp(&left, &right) == Ordering::Greater
    };
    let diff_pos = {
        // W(2 Q^5 - W) is positive when 1 <= W <= Q^5.
        let two_q5 = mul(&from_u64(2), &q5);
        cmp(&two_q5, &w_b) == Ordering::Greater
    };
    let q2_gt = cmp(&q2, &from_u64(2)) == Ordering::Greater;
    check(
        n && diff_pos && q2_gt,
        &format!("identity N > 0 at Q={q} W={w}"),
        failed,
    );
}

fn step_ord(r: u32, k: u32, x: [u32; 4], idx: usize, ell: u32) -> (Ordering, Ordering) {
    let l = x[idx];
    let y = put_side(x, idx, ell);
    let z_l = z_triples(r, k, x);
    let z_dl = z_triples(r, k, double_side1(x));
    let z_ell = z_triples(r, k, y);
    let z_dell = z_triples(r, k, double_side1(y));
    (
        mono_cmp(&z_l, &z_dl, &z_ell, &z_dell),
        pure_cmp(&z_l, &z_dl, &z_ell, &z_dell, l, ell),
    )
}

fn expect_decrease(r: u32, k: u32, x: [u32; 4], idx: usize, ell: u32, failed: &mut u32) -> bool {
    let (mono, pure) = step_ord(r, k, x, idx, ell);
    let ok = mono == Ordering::Less && pure == Ordering::Less;
    if !ok {
        *failed += 1;
        println!("FAIL decrease R={r} K={k} x={x:?} side={idx} ell={ell} mono={mono:?} pure={pure:?}");
    }
    ok
}

fn main() {
    let mut failed = 0u32;
    check_constants(&mut failed);

    identity_n(16, 1, &mut failed);
    identity_n(16, 16, &mut failed);
    identity_n(16, 1_048_576, &mut failed);
    identity_n(16, 1_048_575, &mut failed);
    identity_n(32, 32u64.pow(5), &mut failed);

    let z_l = z_powers_pure(2, [4, 8, 2, 8]);
    let z_dl = z_powers_pure(2, [8, 8, 2, 8]);
    let z_ell = z_powers_pure(2, [4, 8, 3, 8]);
    let z_dell = z_powers_pure(2, [8, 8, 3, 8]);
    let locked = pure_cmp(&z_l, &z_dl, &z_ell, &z_dell, 2, 3);
    check(
        locked == Ordering::Greater,
        "pure sum K=2 breaks ell/L at (4,8,3,8)",
        &mut failed,
    );

    let listed = add(
        &pow_big(&pow_u(11, 60), 2),
        &mul(&pow_u(2, 60), &pow_big(&pow_u(2, 47), 2)),
    );
    check(
        cmp(&z_triples(11, 2, [2, 3, 4, 5]), &listed) == Ordering::Equal,
        "eigenvalue listing matches the closed form at (2,3,4,5)",
        &mut failed,
    );

    let pure_l = z_triples(0, 2, [2, 2, 2, 2]);
    let pure_dl = z_triples(0, 2, [4, 2, 2, 2]);
    let pure_ell = z_triples(0, 2, [2, 2, 3, 2]);
    let pure_dell = z_triples(0, 2, [4, 2, 3, 2]);
    check(
        pure_cmp(&pure_l, &pure_dl, &pure_ell, &pure_dell, 2, 3) == Ordering::Equal,
        "pure triple term meets ell/L with equality at (2,2,2,2) to 3",
        &mut failed,
    );
    check(
        sq_gt_twice(&z_triples(0, 2, [1, 2, 2, 2]), &z_triples(0, 2, [2, 2, 2, 2])),
        "pure triple term has kappa(1) > log 2",
        &mut failed,
    );

    check(
        rho_ord(2, 2, 1) == Ordering::Greater,
        "R=2 K=2 t=1 has K^20 > R^8",
        &mut failed,
    );
    let (s22, d22) = seed_pair(2, 2, 1);
    check(sq_gt_twice(&s22, &d22), "R=2 K=2 t=1 has kappa > log 2", &mut failed);
    let (inc, pure_inc) = step_ord(2, 2, [2, 2, 2, 2], 2, 3);
    check(
        inc == Ordering::Greater && pure_inc == Ordering::Less,
        "R=2 K=2 t=1 increases p_1 from 2 to 3 and still meets ell/L",
        &mut failed,
    );
    let (inc4, pure4) = step_ord(2, 2, [2, 2, 2, 2], 2, 4);
    check(
        inc4 == Ordering::Greater && pure4 == Ordering::Less,
        "R=2 K=2 t=1 increases p_1 from 2 to 4 and still meets ell/L",
        &mut failed,
    );
    let (dec4, pure_dec4) = step_ord(4, 2, [2, 2, 2, 2], 2, 3);
    check(
        rho_ord(4, 2, 1) == Ordering::Greater && dec4 == Ordering::Less && pure_dec4 == Ordering::Less,
        "R=4 K=2 t=1 has K^20 > R^8 and still decreases on the cube",
        &mut failed,
    );

    check(
        rho_ord(2, 3, 1) == Ordering::Greater,
        "R=2 K=3 t=1 has K^20 > R^8",
        &mut failed,
    );
    let (s23, d23) = seed_pair(2, 3, 1);
    check(sq_gt_twice(&s23, &d23), "R=2 K=3 t=1 has kappa > log 2", &mut failed);
    let (inc3, _) = step_ord(2, 3, [2, 2, 2, 2], 2, 3);
    check(
        inc3 == Ordering::Greater,
        "R=2 K=3 t=1 increases p_1 from side 2 to 3 on the cube",
        &mut failed,
    );

    check(
        rho_ord(1, 2, 1) == Ordering::Greater,
        "R=1 K=2 t=1 has K^20 > R^8",
        &mut failed,
    );
    let (s12, d12) = seed_pair(1, 2, 1);
    check(sq_gt_twice(&s12, &d12), "R=1 K=2 t=1 has kappa > log 2", &mut failed);

    check(
        rho_ord(11, 2, 1) == Ordering::Less,
        "R=11 K=2 t=1 has K^20 < R^8",
        &mut failed,
    );
    let (s11, d11) = seed_pair(11, 2, 1);
    check(
        inside_81(&s11, &d11),
        "R=11 K=2 t=1 meets 80 Z_s^2 < 81 Z_d",
        &mut failed,
    );
    check(
        !sq_gt_twice(&s11, &d11),
        "R=11 K=2 t=1 does not have kappa > log 2",
        &mut failed,
    );

    check(
        rho_ord(10, 2, 1) == Ordering::Less,
        "R=10 K=2 t=1 has K^20 < R^8",
        &mut failed,
    );
    let (s10, d10) = seed_pair(10, 2, 1);
    check(
        above_161(&s10, &d10),
        "R=10 K=2 t=1 meets 159 Z_s^2 > 161 Z_d",
        &mut failed,
    );

    check(
        rho_ord(6, 2, 2) == Ordering::Less,
        "R=6 K=2 t=2 has K^{160} < R^{128}",
        &mut failed,
    );
    check(
        rho_ord(2, 2, 2) == Ordering::Greater,
        "R=2 K=2 t=2 has K^{160} > R^{128}",
        &mut failed,
    );
    let (s22t, d22t) = seed_pair(2, 2, 2);
    check(
        sq_gt_twice(&s22t, &d22t),
        "R=2 K=2 t=2 has kappa > log 2",
        &mut failed,
    );

    let explicit: [([u32; 4], usize, u32); 8] = [
        ([2, 2, 2, 2], 2, 3),
        ([2, 2, 2, 2], 1, 4),
        ([2, 2, 2, 3], 3, 5),
        ([2, 2, 3, 4], 1, 6),
        ([2, 3, 4, 5], 2, 6),
        ([3, 3, 3, 3], 3, 4),
        ([2, 2, 2, 8], 3, 9),
        ([4, 4, 4, 4], 1, 5),
    ];
    let mut explicit_ok = 0u32;
    for &(x, idx, ell) in &explicit {
        if expect_decrease(11, 2, x, idx, ell, &mut failed) {
            explicit_ok += 1;
        }
        if expect_decrease(10, 2, x, idx, ell, &mut failed) {
            explicit_ok += 1;
        }
    }
    check(
        explicit_ok == 16,
        "sixteen explicit steps decrease for R=10 and R=11",
        &mut failed,
    );

    let t2_boxes: [([u32; 4], usize, u32); 4] = [
        ([4, 4, 4, 4], 2, 5),
        ([4, 4, 4, 5], 3, 6),
        ([4, 4, 5, 6], 1, 7),
        ([5, 5, 5, 5], 2, 6),
    ];
    let mut t2_ok = 0u32;
    for &(x, idx, ell) in &t2_boxes {
        if expect_decrease(6, 2, x, idx, ell, &mut failed) {
            t2_ok += 1;
        }
    }
    check(t2_ok == 4, "four steps at t=2, R=6, K=2 decrease", &mut failed);

    let mut second_params = 0u32;
    let mut second_steps = 0u32;
    let mut second_fails = 0u32;
    let mut first_params = 0u32;
    let mut first_miss = 0u32;
    let mut cube_increases = 0u32;
    let mut cube_pure_breaks = 0u32;
    for r in 2u32..=14 {
        for k in 2u32..=4 {
            let ord = rho_ord(r, k, 1);
            if ord == Ordering::Less {
                second_params += 1;
                for a in 2u32..=5 {
                    for b in 2u32..=5 {
                        for c in 2u32..=5 {
                            for d in 2u32..=5 {
                                let x = [a, b, c, d];
                                for idx in 1..4 {
                                    let ell = x[idx] + 1;
                                    second_steps += 1;
                                    let (mono, pure) = step_ord(r, k, x, idx, ell);
                                    if mono != Ordering::Less || pure != Ordering::Less {
                                        second_fails += 1;
                                        failed += 1;
                                        println!(
                                            "FAIL grid R={r} K={k} x={x:?} side={idx} ell={ell} mono={mono:?} pure={pure:?}"
                                        );
                                    }
                                }
                            }
                        }
                    }
                }
            } else {
                first_params += 1;
                let (zs, zd) = seed_pair(r, k, 1);
                if !sq_gt_twice(&zs, &zd) {
                    first_miss += 1;
                    failed += 1;
                    println!("FAIL expected kappa>log2 R={r} K={k} t=1");
                }
                let (mono, pure) = step_ord(r, k, [2, 2, 2, 2], 2, 3);
                if mono == Ordering::Greater {
                    cube_increases += 1;
                } else {
                    println!("note first-case cube not increasing R={r} K={k} mono={mono:?}");
                }
                if pure == Ordering::Greater {
                    cube_pure_breaks += 1;
                    println!("note first-case cube breaks ell/L R={r} K={k}");
                }
            }
        }
    }
    check(second_fails == 0, "no second-case grid failure", &mut failed);
    check(first_miss == 0, "every first-case sample has kappa>log2", &mut failed);
    check(second_params > 0, "the second case is nonempty in the grid", &mut failed);
    check(first_params > 0, "the first case is nonempty in the grid", &mut failed);
    check(
        cube_increases > 0,
        "at least one first-case cube increases",
        &mut failed,
    );
    check(
        cube_pure_breaks == 0,
        "no sampled first-case cube breaks ell/L on the one-step from 2 to 3",
        &mut failed,
    );
    println!(
        "grid second_params={second_params} second_steps={second_steps} second_fails={second_fails} first_params={first_params} first_miss={first_miss} cube_increases={cube_increases} cube_pure_breaks={cube_pure_breaks}"
    );

    // One parameter with K=3 on the decreasing side, explicit steps only.
    check(
        rho_ord(16, 3, 1) == Ordering::Less,
        "R=16 K=3 t=1 has K^20 < R^8",
        &mut failed,
    );
    let mut k3_ok = 0u32;
    for &(x, idx, ell) in &explicit {
        if expect_decrease(16, 3, x, idx, ell, &mut failed) {
            k3_ok += 1;
        }
    }
    check(k3_ok == 8, "eight steps decrease for R=16 K=3", &mut failed);

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
        println!("failures {failed}");
    }
}
