// Permutation-invariant pair gas and triple gas.
// The ordinary gas scales exactly by ell/L. The pair gas and the triple gas are strict.
// Their product is strict. Sums are scanned and are not a proof.
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/pure_factor_sym.rs \
//        -o build/pure_factor_sym
//   nice -n 19 build/pure_factor_sym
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

fn above_log2(z_s: &Big, z_d: &Big) -> bool {
    cmp(&mul(z_s, z_s), &mul(&from_u64(2), z_d)) == Ordering::Greater
}

// Permutation-invariant gases built as products of binomial traces.
// Ordinary gas: prod_i (a^{x_i} + 1)^{V/x_i}. Costs scale exactly by ell/L.
// Pair gas: prod_{i<j} (a^{x_i x_j} + 1)^{product of the other two sides}.
// Triple gas: prod_i (a^{V/x_i} + 1)^{x_i}.
// A pure_ord result of Less means p_1(ell) < (ell/L) p_1(L).
// Greater means the pure factor fails. The binary is written outside the repository.

fn one_plus_pow(a: u32, exp_a: u64, power: u64) -> Big {
    let base = add(&pow_u(a, exp_a), &from_u64(1));
    pow_big(&base, power)
}

fn ord_gas(a: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    let mut z = from_u64(1);
    for i in 0..4 {
        z = mul(
            &z,
            &one_plus_pow(a, u64::from(x[i]), v / u64::from(x[i])),
        );
    }
    z
}

fn pair_gas(a: u32, x: [u32; 4]) -> Big {
    let mut z = from_u64(1);
    for i in 0..4 {
        for j in (i + 1)..4 {
            let exp_a = u64::from(x[i]) * u64::from(x[j]);
            let mut others = 1u64;
            for k in 0..4 {
                if k != i && k != j {
                    others *= u64::from(x[k]);
                }
            }
            z = mul(&z, &one_plus_pow(a, exp_a, others));
        }
    }
    z
}

fn triple_gas(a: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    let mut z = from_u64(1);
    for i in 0..4 {
        z = mul(
            &z,
            &one_plus_pow(a, v / u64::from(x[i]), u64::from(x[i])),
        );
    }
    z
}

fn sum_gas(a: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    let mut z = zero();
    for i in 0..4 {
        z = add(
            &z,
            &one_plus_pow(a, u64::from(x[i]), v / u64::from(x[i])),
        );
    }
    z
}

fn product_num(ao: u32, ap: u32, at: u32, x: [u32; 4]) -> Big {
    mul(&mul(&ord_gas(ao, x), &pair_gas(ap, x)), &triple_gas(at, x))
}

fn mix(n1: &Big, base1: u32, c1: u64, n2: &Big, base2: u32, c2: u64, v: u64) -> Big {
    let left = mul(n1, &pow_u(base2, c2 * v));
    let right = mul(n2, &pow_u(base1, c1 * v));
    add(&left, &right)
}

fn gas_plus_volume(a: u32, r: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    add(&ord_gas(a, x), &mul(&pow_u(r, v), &pow_u(a, 4 * v)))
}

fn pair_plus_volume(a: u32, r: u32, x: [u32; 4]) -> Big {
    let v = vol(x);
    add(&pair_gas(a, x), &mul(&pow_u(r, v), &pow_u(a, 6 * v)))
}

fn factor_at(z_l: &Big, z_dl: &Big, z_ell: &Big, z_dell: &Big, l: u32, ell: u32) -> Ordering {
    pure_ord(z_l, z_dl, z_ell, z_dell, l, ell)
}

fn on_pair(z_of: &dyn Fn([u32; 4]) -> Big, base: [u32; 4], idx: usize, ell: u32) -> Ordering {
    let l = base[idx];
    let y = with_side(base, idx, ell);
    factor_at(
        &z_of(base),
        &z_of(double_side(base, 0)),
        &z_of(y),
        &z_of(double_side(y, 0)),
        l,
        ell,
    )
}

struct Scan {
    tested: u32,
    hits: u32,
    borders: u32,
}

fn scan_one(name: &str, z_of: &dyn Fn([u32; 4]) -> Big, base: [u32; 4], idx: usize, ell: u32, scan: &mut Scan, failed: &mut u32) {
    let seed = [1u32, 2, 2, 2];
    let z_s = z_of(seed);
    let z_d = z_of(double_side(seed, 0));
    let ord = on_pair(z_of, base, idx, ell);
    scan.tested += 1;
    let under = inside_81(&z_s, &z_d);
    let over2 = above_log2(&z_s, &z_d);
    if ord == Ordering::Greater && under {
        scan.hits += 1;
        *failed += 1;
        println!("HIT {name} base={base:?} side {idx} -> {ell}");
    } else if ord == Ordering::Greater && !over2 {
        scan.borders += 1;
        *failed += 1;
        println!("BORDER {name} base={base:?} side {idx} -> {ell}");
    }
}

fn main() {
    let mut failed = 0u32;

    check(3 * 4 == 12, "3*4 = 12", &mut failed);
    check(12 * 2 == 24, "12*2 = 24", &mut failed);
    check(3 * 2 == 6, "3*2 = 6", &mut failed);
    check(6 * 2 == 12, "6*2 = 12", &mut failed);
    check(64 * 64 == 4096, "64^2 = 4096", &mut failed);
    check(80 * 24 < 4096, "80*24 < 64^2", &mut failed);
    check(8 * 8 * 8 * 8 == 4096, "8^4 = 4096", &mut failed);
    check(80 * 12 < 4096, "80*12 < 8^4", &mut failed);
    check(16 * 256 == 4096, "16*256 = 4096", &mut failed);
    check(128 * 128 == 16384, "128^2 = 16384", &mut failed);
    check(4096 * 4 == 16384, "4096*4 = 16384", &mut failed);
    check(16 * 4 == 64, "16*4 = 64", &mut failed);
    check(65536 == 16384 * 4, "16^4 = 65536", &mut failed);
    check(12 / 4 == 3, "12/4 = 3", &mut failed);
    check(64 + 24 + 3 == 91, "64+24+3 = 91", &mut failed);
    check(80 * 91 < 16384, "80*91 < 16384", &mut failed);

    let cube = [2u32, 2, 2, 2];
    let wide = [4u32, 8, 2, 8];
    let mid = [2u32, 4, 2, 4];

    check(
        on_pair(&|x| z_volume(2, x), wide, 2, 3) == Ordering::Equal,
        "lock: pure volume comparison Equal",
        &mut failed,
    );
    check(
        on_pair(&|x| z_pure(2, x), wide, 2, 3) == Ordering::Greater,
        "lock: pure sum breaks 3/2",
        &mut failed,
    );
    check(
        above_log2(&z_pure(2, [1, 2, 2, 2]), &z_pure(2, [2, 2, 2, 2])),
        "lock: pure sum seed cost above log 2",
        &mut failed,
    );
    check(
        on_pair(&|x| z_model(16, 2, x), wide, 2, 3) == Ordering::Greater,
        "lock: asymmetric trace breaks 3/2",
        &mut failed,
    );
    check(
        inside_81(&z_model(16, 2, [1, 2, 2, 2]), &z_model(16, 2, [2, 2, 2, 2])),
        "lock: asymmetric trace meets 80 Z^2 < 81 Z",
        &mut failed,
    );

    check(
        on_pair(&|x| ord_gas(2, x), cube, 2, 3) == Ordering::Equal,
        "lock: ordinary gas a=2 meets ell/L exactly",
        &mut failed,
    );
    check(
        on_pair(&|x| ord_gas(4096, x), cube, 2, 3) == Ordering::Equal,
        "lock: ordinary gas a=4096 meets ell/L exactly",
        &mut failed,
    );

    check(
        on_pair(&|x| pair_gas(64, x), cube, 2, 3) == Ordering::Less,
        "pair gas a=64 is strict on (2,2,2,2) to 3",
        &mut failed,
    );
    check(
        on_pair(&|x| pair_gas(64, x), cube, 2, 4) == Ordering::Less,
        "pair gas a=64 is strict on (2,2,2,2) to 4",
        &mut failed,
    );
    check(
        on_pair(&|x| pair_gas(64, x), mid, 2, 3) == Ordering::Less,
        "pair gas a=64 is strict on (2,4,2,4) to 3",
        &mut failed,
    );
    check(
        on_pair(&|x| pair_gas(2, x), wide, 2, 3) == Ordering::Less,
        "pair gas a=2 is strict on (4,8,2,8) to 3",
        &mut failed,
    );
    check(
        inside_81(&pair_gas(64, [1, 2, 2, 2]), &pair_gas(64, [2, 2, 2, 2])),
        "pair gas a=64 meets 80 Z^2 < 81 Z",
        &mut failed,
    );

    check(
        on_pair(&|x| triple_gas(8, x), cube, 2, 3) == Ordering::Less,
        "triple gas a=8 is strict on (2,2,2,2) to 3",
        &mut failed,
    );
    check(
        on_pair(&|x| triple_gas(8, x), cube, 2, 4) == Ordering::Less,
        "triple gas a=8 is strict on (2,2,2,2) to 4",
        &mut failed,
    );
    check(
        on_pair(&|x| triple_gas(8, x), mid, 2, 3) == Ordering::Less,
        "triple gas a=8 is strict on (2,4,2,4) to 3",
        &mut failed,
    );
    check(
        on_pair(&|x| triple_gas(2, x), wide, 2, 3) == Ordering::Less,
        "triple gas a=2 is strict on (4,8,2,8) to 3",
        &mut failed,
    );
    check(
        inside_81(&triple_gas(8, [1, 2, 2, 2]), &triple_gas(8, [2, 2, 2, 2])),
        "triple gas a=8 meets 80 Z^2 < 81 Z",
        &mut failed,
    );

    let prod = |x: [u32; 4]| product_num(4096, 128, 16, x);
    check(
        on_pair(&prod, cube, 2, 3) == Ordering::Less,
        "product of the three gases is strict on (2,2,2,2) to 3",
        &mut failed,
    );
    check(
        on_pair(&prod, cube, 2, 4) == Ordering::Less,
        "product of the three gases is strict on (2,2,2,2) to 4",
        &mut failed,
    );
    check(
        on_pair(&prod, mid, 2, 3) == Ordering::Less,
        "product of the three gases is strict on (2,4,2,4) to 3",
        &mut failed,
    );
    check(
        inside_81(&prod([1, 2, 2, 2]), &prod([2, 2, 2, 2])),
        "product of the three gases meets 80 Z^2 < 81 Z",
        &mut failed,
    );
    check(
        above_log2(&sum_gas(2, [1, 2, 2, 2]), &sum_gas(2, [2, 2, 2, 2])),
        "sum of four gas factors, a=2, has seed cost above log 2",
        &mut failed,
    );
    check(
        above_log2(&sum_gas(64, [1, 2, 2, 2]), &sum_gas(64, [2, 2, 2, 2])),
        "sum of four gas factors, a=64, has seed cost above log 2",
        &mut failed,
    );

    let mut scan = Scan { tested: 0, hits: 0, borders: 0 };
    let boxes = [cube, mid, [2u32, 2, 2, 4]];
    for base in boxes {
        for ell in [3u32, 4] {
            if ell <= base[2] {
                continue;
            }
            scan_one("sum-gas", &|x| sum_gas(2, x), base, 2, ell, &mut scan, &mut failed);
            scan_one("sum-gas", &|x| sum_gas(8, x), base, 2, ell, &mut scan, &mut failed);
            scan_one("sum-gas", &|x| sum_gas(64, x), base, 2, ell, &mut scan, &mut failed);
            for a in [2u32, 4, 8] {
                for b in [2u32, 4, 8] {
                    scan_one(
                        "ord+pair",
                        &|x| {
                            let v = vol(x);
                            mix(&ord_gas(a, x), a, 4, &pair_gas(b, x), b, 6, v)
                        },
                        base,
                        2,
                        ell,
                        &mut scan,
                        &mut failed,
                    );
                    scan_one(
                        "ord+triple",
                        &|x| {
                            let v = vol(x);
                            mix(&ord_gas(a, x), a, 4, &triple_gas(b, x), b, 4, v)
                        },
                        base,
                        2,
                        ell,
                        &mut scan,
                        &mut failed,
                    );
                    scan_one(
                        "pair+triple",
                        &|x| {
                            let v = vol(x);
                            mix(&pair_gas(a, x), a, 6, &triple_gas(b, x), b, 4, v)
                        },
                        base,
                        2,
                        ell,
                        &mut scan,
                        &mut failed,
                    );
                }
            }
            for a in 2u32..=5 {
                for b in (a + 1)..=6 {
                    scan_one(
                        "two-ord",
                        &|x| {
                            let v = vol(x);
                            mix(&ord_gas(a, x), a, 4, &ord_gas(b, x), b, 4, v)
                        },
                        base,
                        2,
                        ell,
                        &mut scan,
                        &mut failed,
                    );
                }
            }
            for a in [2u32, 4, 8] {
                for r in [2u32, 3] {
                    scan_one(
                        "ord+volume",
                        &|x| gas_plus_volume(a, r, x),
                        base,
                        2,
                        ell,
                        &mut scan,
                        &mut failed,
                    );
                    scan_one(
                        "pair+volume",
                        &|x| pair_plus_volume(a, r, x),
                        base,
                        2,
                        ell,
                        &mut scan,
                        &mut failed,
                    );
                }
            }
        }
    }

    check(scan.hits == 0, "no scanned mixture meets the 81 screen and breaks the factor", &mut failed);
    check(
        scan.borders == 0,
        "no scanned mixture has seed cost at most log 2 and breaks the factor",
        &mut failed,
    );
    println!(
        "scanned {} mixtures, hits {}, borders {}",
        scan.tested, scan.hits, scan.borders
    );

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("{failed} CHECKS FAILED");
    }
}
