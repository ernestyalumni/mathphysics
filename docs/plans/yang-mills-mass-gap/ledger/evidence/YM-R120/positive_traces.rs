// Exact tests of the positive statements in YM-R120.
//
// Two ordinary traces, neither used to choose a constant in those
// statements: Z = 2^V + sum_i 3^{V/x_i} and Z = 4^V + sum_i 3^{V/x_i}.
// The first is the trace of Section 4, used there only below the seed
// scale. Item 6 uses two further ordinary traces, and one witness whose
// vacuum cost is large. Item 5 uses two positive 2 by 2 transfer matrices.
// No floating point is used. Standard library only.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R120/positive_traces.rs
//        -o build/positive_traces
//   nice -n 19 build/positive_traces

use std::cmp::Ordering;
use std::io::{self, Write};

#[derive(Clone)]
struct Big {
    d: Vec<u64>,
}

fn say(line: &str) {
    println!("{line}");
    let _ = io::stdout().flush();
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

fn bitlen(a: &Big) -> u32 {
    match a.d.last() {
        None => 0,
        Some(&top) => (a.d.len() as u32 - 1) * 64 + (64 - top.leading_zeros()),
    }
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
    assert!(cmp(a, b) != Ordering::Less, "subtraction underflow");
    let mut d = a.d.clone();
    let mut borrow = 0i128;
    for i in 0..d.len() {
        let bv = if i < b.d.len() { b.d[i] as i128 } else { 0 };
        let cur = d[i] as i128 - bv - borrow;
        if cur < 0 {
            d[i] = (cur + (1i128 << 64)) as u64;
            borrow = 1;
        } else {
            d[i] = cur as u64;
            borrow = 0;
        }
    }
    assert!(borrow == 0, "borrow escaped");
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

fn rising(from: u32, to: u32) -> Big {
    let mut a = from_u64(1);
    let mut k = from + 1;
    while k <= to {
        a = mul(&a, &from_u64(u64::from(k)));
        k += 1;
    }
    a
}

fn to_u128(a: &Big) -> Option<u128> {
    if a.d.len() > 2 {
        return None;
    }
    let lo = if a.d.is_empty() { 0u128 } else { a.d[0] as u128 };
    let hi = if a.d.len() == 2 { a.d[1] as u128 } else { 0 };
    Some(lo | (hi << 64))
}

/// Strict upper bound of exp(u/v): numerator / denominator.
/// The sum runs through degree n-1, and the remainder is the geometric majorant.
fn exp_upper(u: &Big, v: &Big, n: u32) -> Option<(Big, Big)> {
    if n == 0 || cmp(u, v) != Ordering::Less {
        return None;
    }
    let fact_n = rising(0, n);
    let v_pow = pow_big(v, n - 1);
    let gap = sub(v, u);
    let den = mul(&mul(&v_pow, &fact_n), &gap);
    let mut num = pow_big(u, n);
    for j in 0..n {
        let term = mul(
            &mul(&pow_big(u, j), &pow_big(v, n - 1 - j)),
            &mul(&rising(j, n), &gap),
        );
        num = add(&num, &term);
    }
    Some((num, den))
}

/// Strict lower bound of exp(u/v), the partial sum through degree n.
fn exp_lower(u: &Big, v: &Big, n: u32) -> (Big, Big) {
    let fact_n = rising(0, n);
    let den = mul(&pow_big(v, n), &fact_n);
    let mut num = zero();
    for j in 0..=n {
        let term = mul(&pow_big(u, j), &mul(&pow_big(v, n - j), &rising(j, n)));
        num = add(&num, &term);
    }
    (num, den)
}

fn proves_exp_lt(u: &Big, v: &Big, tn: &Big, td: &Big) -> bool {
    if cmp(u, &zero()) == Ordering::Equal {
        return cmp(td, tn) == Ordering::Less;
    }
    for n in [4u32, 8, 12, 20, 32] {
        if let Some((num, den)) = exp_upper(u, v, n) {
            let left = mul(&num, td);
            let right = mul(tn, &den);
            if cmp(&left, &right) != Ordering::Greater {
                return true;
            }
        }
    }
    false
}

fn proves_exp_gt(u: &Big, v: &Big, tn: &Big, td: &Big) -> bool {
    if cmp(u, &zero()) == Ordering::Equal {
        return cmp(tn, td) == Ordering::Less;
    }
    for n in [4u32, 8, 12, 20, 32] {
        let (num, den) = exp_lower(u, v, n);
        let left = mul(&num, td);
        let right = mul(tn, &den);
        if cmp(&left, &right) != Ordering::Less {
            return true;
        }
    }
    false
}

fn volume(s: [u32; 4]) -> u32 {
    s[0] * s[1] * s[2] * s[3]
}

fn partition(s: [u32; 4], root: u64, pert: u64) -> Big {
    let v = volume(s);
    let mut z = pow_big(&from_u64(root), v);
    for xi in s {
        z = add(&z, &pow_big(&from_u64(pert), v / xi));
    }
    z
}

fn combine(parts: &[(&Big, u32)]) -> Big {
    let mut acc = from_u64(1);
    for (base, exp) in parts {
        if *exp > 0 {
            acc = mul(&acc, &pow_big(base, *exp));
        }
    }
    acc
}

fn report_le(left: &Big, right: &Big, name: &str, failed: &mut u32) {
    let holds = cmp(left, right) != Ordering::Greater;
    if holds {
        let gap = bitlen(&sub(right, left));
        println!("ok {name} (slack bits {gap})");
    } else {
        *failed += 1;
        println!("FAIL {name}");
    }
    let _ = io::stdout().flush();
}

fn report_ge(left: &Big, right: &Big, name: &str, failed: &mut u32) {
    let holds = cmp(left, right) != Ordering::Less;
    if holds {
        let gap = bitlen(&sub(left, right));
        println!("ok {name} (slack bits {gap})");
    } else {
        *failed += 1;
        println!("FAIL {name}");
    }
    let _ = io::stdout().flush();
}

fn report_gt(left: &Big, right: &Big, name: &str, failed: &mut u32) {
    let holds = cmp(left, right) == Ordering::Greater;
    if holds {
        let gap = bitlen(&sub(left, right));
        println!("ok {name} (slack bits {gap})");
    } else {
        *failed += 1;
        println!("FAIL {name}");
    }
    let _ = io::stdout().flush();
}

fn report_pure(left: &Big, right: &Big, name: &str) -> bool {
    let holds = cmp(left, right) != Ordering::Greater;
    if holds {
        println!("pure-factor holds {name}");
    } else {
        println!("pure-factor FAIL {name}");
    }
    let _ = io::stdout().flush();
    holds
}

fn pure_pair(zl: &Big, zdl: &Big, zx: &Big, zdx: &Big, ell: u32, lside: u32) -> (Big, Big) {
    let left = combine(&[(zl, 2 * lside), (zdx, ell)]);
    let right = combine(&[(zdl, lside), (zx, 2 * ell)]);
    (left, right)
}

fn repaired_pair(
    zl: &Big,
    zdl: &Big,
    zx: &Big,
    zdx: &Big,
    zdy: &Big,
    ell: u32,
    lside: u32,
) -> (Big, Big) {
    let left = combine(&[(zl, 4 * lside), (zdx, 2 * ell), (zdy, ell)]);
    let right = combine(&[(zdl, 2 * lside), (zx, 4 * ell), (zdx, 2 * ell)]);
    (left, right)
}

fn seeded_pair(
    zl: &Big,
    zdl: &Big,
    zx: &Big,
    zdx: &Big,
    zs: &Big,
    zds: &Big,
    ell: u32,
    lside: u32,
    c_factor: u32,
) -> (Big, Big) {
    let left = combine(&[(zl, 4 * lside), (zdx, 2 * ell), (zds, ell * c_factor)]);
    let right = combine(&[
        (zdl, 2 * lside),
        (zx, 4 * ell),
        (zs, 2 * ell * c_factor),
    ]);
    (left, right)
}

#[derive(Clone)]
struct Mat {
    a: Big,
    b: Big,
    c: Big,
    d: Big,
}

fn mmul(x: &Mat, y: &Mat) -> Mat {
    Mat {
        a: add(&mul(&x.a, &y.a), &mul(&x.b, &y.c)),
        b: add(&mul(&x.a, &y.b), &mul(&x.b, &y.d)),
        c: add(&mul(&x.c, &y.a), &mul(&x.d, &y.c)),
        d: add(&mul(&x.c, &y.b), &mul(&x.d, &y.d)),
    }
}

fn mpow(m: &Mat, exp: u32) -> Mat {
    let mut result = Mat {
        a: from_u64(1),
        b: zero(),
        c: zero(),
        d: from_u64(1),
    };
    let mut b = m.clone();
    let mut e = exp;
    while e > 0 {
        if e & 1 == 1 {
            result = mmul(&result, &b);
        }
        e >>= 1;
        if e > 0 {
            b = mmul(&b, &b);
        }
    }
    result
}

fn trace(m: &Mat) -> Big {
    add(&m.a, &m.d)
}

fn det_positive_roots(m: &Mat) -> bool {
    let tr = trace(m);
    let det = sub(&mul(&m.a, &m.d), &mul(&m.b, &m.c));
    cmp(&tr, &zero()) == Ordering::Greater
        && cmp(&det, &zero()) == Ordering::Greater
        && cmp(&mul(&tr, &tr), &mul(&from_u64(4), &det)) == Ordering::Greater
}

fn abs_diff(a: &Big, b: &Big) -> Big {
    match cmp(a, b) {
        Ordering::Less => sub(b, a),
        _ => sub(a, b),
    }
}

fn sector_a0_sum(x1: u32, x2: u32) -> Big {
    let area = u64::from(x1) * u64::from(x2);
    add(
        &add(&pow_big(&from_u64(2), area as u32), &pow_big(&from_u64(3), x1)),
        &pow_big(&from_u64(3), x2),
    )
}

fn sector_a1_ends(x1: u32, x2: u32) -> Big {
    add(&pow_big(&from_u64(3), x1), &pow_big(&from_u64(3), x2))
}

fn area_power_two(x1: u32, x2: u32) -> Big {
    pow_big(&from_u64(2), x1 * x2)
}

fn coeff_pair(a0: &Big, a1: &Big, area: u32) -> (Big, Big) {
    let left = pow_big(a0, 128);
    let right = mul(&pow_big(a1, 128), &pow_big(&from_u64(100), area));
    (left, right)
}

fn monotone_pair(small: &Big, large: &Big, area_s: u32, area_l: u32) -> (Big, Big) {
    let left = pow_big(small, area_l);
    let right = pow_big(large, area_s);
    (left, right)
}

fn run_trace_model(root: u64, pert: u64, tag: &str, failed: &mut u32, pure_fail: &mut u32) {
    say(&format!("-- trace {tag}"));
    let seed = [2u32, 4, 4, 4];
    let seed_d = [4u32, 4, 4, 4];
    let zs = partition(seed, root, pert);
    let zds = partition(seed_d, root, pert);
    let eighty = mul(&from_u64(80), &pow_big(&zs, 2));
    let eighty_one = mul(&from_u64(81), &zds);
    report_le(&eighty, &eighty_one, &format!("{tag} kappa(2) < 1/80"), failed);

    let scales = [
        (1u32, 4u32, 4u32, [5u32, 6, 7, 8]),
        (1, 4, 8, [5, 8, 0, 0]),
        (2, 4, 4, [5, 0, 0, 0]),
    ];
    for (kscale, lside, mside, ells) in scales {
        let n = 2u32.pow(kscale) * 2;
        let c_factor = (2u32.pow(kscale + 1) - 1).pow(2) * (mside / 2 - 1);
        let x = [n, 2 * n, lside, mside];
        let dx = [2 * n, 2 * n, lside, mside];
        let dy = [2 * n, 2 * n, 2 * lside, mside];
        let zx = partition(x, root, pert);
        let zdx = partition(dx, root, pert);
        let zdy = partition(dy, root, pert);
        let (pleft, pright) = {
            let left = combine(&[(&zdx, 2), (&zds, c_factor)]);
            let right = combine(&[(&zdy, 1), (&zs, 2 * c_factor)]);
            (left, right)
        };
        report_le(
            &pleft,
            &pright,
            &format!("{tag} p3 k={kscale} M={mside} C={c_factor}"),
            failed,
        );
        for ell in ells {
            if ell == 0 {
                continue;
            }
            let xl = [n, 2 * n, ell, mside];
            let dl = [2 * n, 2 * n, ell, mside];
            let zl = partition(xl, root, pert);
            let zdl = partition(dl, root, pert);
            let (left, right) = pure_pair(&zl, &zdl, &zx, &zdx, ell, lside);
            let label = format!("{tag} k={kscale} L={lside} M={mside} ell={ell}");
            if !report_pure(&left, &right, &label) {
                *pure_fail += 1;
            }
            let (rleft, rright) = repaired_pair(&zl, &zdl, &zx, &zdx, &zdy, ell, lside);
            report_le(&rleft, &rright, &format!("repaired {label}"), failed);
            let (sleft, sright) =
                seeded_pair(&zl, &zdl, &zx, &zdx, &zs, &zds, ell, lside, c_factor);
            report_le(&sleft, &sright, &format!("seeded {label}"), failed);
        }
    }
}

fn run_matrix(m: &Mat, tag: &str, failed: &mut u32) {
    say(&format!("-- transfer {tag}"));
    check(
        cmp(&m.a, &zero()) == Ordering::Greater
            && cmp(&m.b, &zero()) == Ordering::Greater
            && cmp(&m.c, &zero()) == Ordering::Greater
            && cmp(&m.d, &zero()) == Ordering::Greater,
        &format!("{tag} positive entries"),
        failed,
    );
    check(
        det_positive_roots(m),
        &format!("{tag} two positive eigenvalues"),
        failed,
    );
    let mut found = 0u32;
    for h in 1u32..=12 {
        let zh = trace(&mpow(m, h));
        let z2 = trace(&mpow(m, 2 * h));
        let num = pow_big(&zh, 2);
        if proves_exp_gt(&from_u64(1), &from_u64(5), &num, &z2) {
            found = h;
            println!("period threshold h={h} for {tag}");
            break;
        }
    }
    check(found > 0, &format!("{tag} some h has p < 1/5"), failed);
    if found == 0 {
        return;
    }
    let h = found;
    let zh = trace(&mpow(m, h));
    let z2h = trace(&mpow(m, 2 * h));
    let ep = pow_big(&zh, 2);
    let pairs = [(h, 2 * h), (h, h + 1), (2 * h - 1, 2 * h)];
    for (k1, k2) in pairs {
        let p1 = mpow(m, k1);
        let p2 = mpow(m, k2);
        let z1 = trace(&p1);
        let z2 = trace(&p2);
        let cross = abs_diff(&mul(&p1.a, &z2), &mul(&p2.a, &z1));
        let den = mul(&z1, &z2);
        let five = mul(&from_u64(5), &den);
        let tight_v = add(&mul(&from_u64(4), &den), &cross);
        let name = format!("{tag} periods {k1},{k2}");
        check(
            proves_exp_lt(&cross, &five, &ep, &z2h),
            &format!("{name} within 5p"),
            failed,
        );
        check(
            proves_exp_lt(&cross, &tight_v, &ep, &z2h),
            &format!("{name} within 4p/(1-p)"),
            failed,
        );
    }
}

fn main() {
    let mut failed: u32 = 0;
    let mut pure_fail: u32 = 0;

    check(to_u128(&pow_big(&from_u64(3), 5)) == Some(243), "3^5 = 243", &mut failed);
    check(to_u128(&pow_big(&from_u64(2), 10)) == Some(1024), "2^10 = 1024", &mut failed);
    check(bitlen(&pow_big(&from_u64(2), 64)) == 65, "bit length of 2^64 is 65", &mut failed);
    let big = sub(&from_u64(1 << 63), &from_u64(1));
    let sq = mul(&big, &big);
    check(bitlen(&sq) == 126, "(2^63-1)^2 has 126 bits", &mut failed);

    let (up_n, up_d) = exp_upper(&from_u64(1), &from_u64(2), 4).unwrap();
    check(to_u128(&up_n) == Some(317), "exp upper numerator 317", &mut failed);
    check(to_u128(&up_d) == Some(192), "exp upper denominator 192", &mut failed);
    let (lo_n, lo_d) = exp_lower(&from_u64(1), &from_u64(2), 4);
    check(to_u128(&lo_n) == Some(633), "exp lower numerator 633", &mut failed);
    check(to_u128(&lo_d) == Some(384), "exp lower denominator 384", &mut failed);
    check(
        proves_exp_lt(&from_u64(1), &from_u64(2), &from_u64(2), &from_u64(1)),
        "exp(1/2) < 2",
        &mut failed,
    );
    check(
        !proves_exp_lt(&from_u64(1), &from_u64(2), &from_u64(41), &from_u64(25)),
        "the upper bound does not claim exp(1/2) < 41/25",
        &mut failed,
    );
    check(
        proves_exp_gt(&from_u64(1), &from_u64(2), &from_u64(41), &from_u64(25)),
        "exp(1/2) > 41/25",
        &mut failed,
    );

    // e < 3 by the degree-5 sum plus the geometric remainder, denominator 4320.
    let mut partial = 0u32;
    let mut m = 0u32;
    let mut fact = 1u32;
    while m <= 5 {
        if m > 0 {
            fact *= m;
        }
        partial += 4320 / fact;
        m += 1;
    }
    check(fact == 120, "5! = 120", &mut failed);
    check(partial == 11736, "degree-5 numerator is 11736", &mut failed);
    check(partial + 7 == 11743, "remainder adds 7", &mut failed);
    check(11743 < 3 * 4320, "e < 3", &mut failed);
    check(1u32 << 11 == 2048, "2^11 = 2048", &mut failed);
    check(2048 > 3, "2^11 > e", &mut failed);
    check(11 < 200, "1/11 > 1/200", &mut failed);

    // Direction locks. H drops when 36^8 > 90^6. The coefficient is the other way.
    let small_h = sector_a1_ends(2, 3);
    let large_h = sector_a1_ends(2, 4);
    check(to_u128(&small_h) == Some(36), "3^2+3^3 = 36", &mut failed);
    check(to_u128(&large_h) == Some(90), "3^2+3^4 = 90", &mut failed);
    let (h_left, h_right) = monotone_pair(&small_h, &large_h, 6, 8);
    check(
        cmp(&h_left, &h_right) == Ordering::Greater,
        "36^8 > 90^6",
        &mut failed,
    );
    let (c_left, c_right) = coeff_pair(&from_u64(4), &from_u64(1), 2);
    check(
        cmp(&c_left, &c_right) == Ordering::Greater,
        "4^128 > 100^2",
        &mut failed,
    );

    if failed > 0 {
        println!("A CHECK FAILED");
        return;
    }

    say("-- regression on the known short box");
    let root = 2u64;
    let pert = 3u64;
    let x = [1u32, 2, 2, 2];
    let xl = [1u32, 2, 3, 2];
    let dx = [2u32, 2, 2, 2];
    let dl = [2u32, 2, 3, 2];
    let dy = [2u32, 2, 4, 2];
    let zx = partition(x, root, pert);
    let zl = partition(xl, root, pert);
    let zdx = partition(dx, root, pert);
    let zdl = partition(dl, root, pert);
    let zdy = partition(dy, root, pert);
    check(to_u128(&zx) == Some(7060), "Z(1,2,2,2) = 7060", &mut failed);
    check(to_u128(&zdx) == Some(91_780), "Z(2,2,2,2) = 91780", &mut failed);
    check(to_u128(&zl) == Some(537_076), "Z(1,2,2,3) = 537076", &mut failed);
    check(to_u128(&zdl) == Some(18_378_100), "Z(2,2,2,3) = 18378100", &mut failed);
    let (pleft, pright) = pure_pair(&zl, &zdl, &zx, &zdx, 3, 2);
    check(
        cmp(&pleft, &pright) == Ordering::Greater,
        "pure factor 3/2 fails at (1,2,2,3)",
        &mut failed,
    );
    let (rleft, rright) = repaired_pair(&zl, &zdl, &zx, &zdx, &zdy, 3, 2);
    report_le(&rleft, &rright, "repaired bound holds at (1,2,2,3)", &mut failed);
    if failed > 0 {
        println!("A CHECK FAILED");
        return;
    }

    run_trace_model(2, 3, "R2K3", &mut failed, &mut pure_fail);
    run_trace_model(4, 3, "R4K3", &mut failed, &mut pure_fail);
    println!("pure-factor failures on the seed-scale boxes: {pure_fail}");

    let t41 = Mat {
        a: from_u64(4),
        b: from_u64(1),
        c: from_u64(1),
        d: from_u64(2),
    };
    let squared = mpow(&t41, 2);
    check(to_u128(&squared.a) == Some(17), "T^2_11 = 17", &mut failed);
    check(to_u128(&squared.b) == Some(6), "T^2_12 = 6", &mut failed);
    check(to_u128(&squared.d) == Some(5), "T^2_22 = 5", &mut failed);
    run_matrix(&t41, "T=[[4,1],[1,2]]", &mut failed);
    let t52 = Mat {
        a: from_u64(5),
        b: from_u64(2),
        c: from_u64(1),
        d: from_u64(3),
    };
    run_matrix(&t52, "T=[[5,2],[1,3]]", &mut failed);

    say("-- item 6 sectors");
    let planes = [(8u32, 16u32), (8, 17), (9, 16), (15, 16), (8, 20), (20, 40), (8, 8), (8, 15)];
    for (x1, x2) in planes {
        let area = x1 * x2;
        let dominates = x1.min(x2) >= 8 && x1.max(x2) >= 16;
        let a0 = sector_a0_sum(x1, x2);
        let a1 = from_u64(1);
        let (left, right) = coeff_pair(&a0, &a1, area);
        let tag = format!("Sa ({x1},{x2})");
        if dominates {
            report_gt(&left, &right, &format!("coefficient {tag}"), &mut failed);
        } else if cmp(&left, &right) == Ordering::Greater {
            println!("coefficient holds off the hypothesis {tag}");
        } else {
            println!("coefficient fails off the hypothesis {tag}");
        }
        let b0 = area_power_two(x1, x2);
        let b1 = sector_a1_ends(x1, x2);
        let (left, right) = coeff_pair(&b0, &b1, area);
        let tag = format!("Sb ({x1},{x2})");
        if dominates {
            report_gt(&left, &right, &format!("coefficient {tag}"), &mut failed);
        } else if cmp(&left, &right) == Ordering::Greater {
            println!("coefficient holds off the hypothesis {tag}");
        } else {
            println!("coefficient fails off the hypothesis {tag}");
        }
    }

    let b = (8u32, 16u32);
    let bd = (16u32, 16u32);
    let a_b = sector_a0_sum(b.0, b.1);
    let a_d = sector_a0_sum(bd.0, bd.1);
    let hleft = mul(&from_u64(200), &pow_big(&a_b, 2));
    let hright = mul(&from_u64(201), &a_d);
    report_le(&hleft, &hright, "Sa vacuum cost h < 1/200", &mut failed);
    check(
        cmp(&from_u64(300), &a_b) == Ordering::Less,
        "Sa rho(8,16) < 1/300",
        &mut failed,
    );
    let b0 = area_power_two(8, 16);
    let b0d = area_power_two(16, 16);
    let bleft = mul(&from_u64(200), &pow_big(&b0, 2));
    let bright = mul(&from_u64(201), &b0d);
    report_le(&bleft, &bright, "Sb vacuum cost h < 1/200", &mut failed);
    let b1 = sector_a1_ends(8, 16);
    check(
        cmp(&mul(&from_u64(300), &b1), &b0) == Ordering::Less,
        "Sb rho(8,16) < 1/300",
        &mut failed,
    );

    let mono = [((8u32, 16u32), (8u32, 17u32)), ((8, 16), (9, 16)), ((8, 16), (8, 20))];
    for ((x1, x2), (y1, y2)) in mono {
        let s = sector_a0_sum(x1, x2);
        let l = sector_a0_sum(y1, y2);
        let (left, right) = monotone_pair(&s, &l, x1 * x2, y1 * y2);
        report_ge(
            &left,
            &right,
            &format!("Sa H0 decreases ({x1},{x2}) to ({y1},{y2})"),
            &mut failed,
        );
        let s1 = sector_a1_ends(x1, x2);
        let l1 = sector_a1_ends(y1, y2);
        let (left, right) = monotone_pair(&s1, &l1, x1 * x2, y1 * y2);
        report_ge(
            &left,
            &right,
            &format!("Sb H1 decreases ({x1},{x2}) to ({y1},{y2})"),
            &mut failed,
        );
        let s0 = area_power_two(x1, x2);
        let l0 = area_power_two(y1, y2);
        let (left, right) = monotone_pair(&s0, &l0, x1 * x2, y1 * y2);
        check(
            cmp(&left, &right) == Ordering::Equal,
            &format!("Sb H0 constant ({x1},{x2}) to ({y1},{y2})"),
            &mut failed,
        );
    }

    say("-- cost witness outside item 6");
    let w_b = add(&pow_big(&from_u64(2), 8), &pow_big(&from_u64(2), 16));
    let w_d = add(&pow_big(&from_u64(2), 16), &pow_big(&from_u64(2), 16));
    check(to_u128(&w_b) == Some(65_792), "W(8,16) = 65792", &mut failed);
    check(to_u128(&w_d) == Some(131_072), "W(16,16) = 131072", &mut failed);
    check(
        cmp(&pow_big(&w_b, 2), &mul(&from_u64(2), &w_d)) == Ordering::Greater,
        "W has e^h > 2, hence h > 1/200",
        &mut failed,
    );
    check(
        cmp(&from_u64(300), &w_b) == Ordering::Less,
        "W still has rho(8,16) < 1/300",
        &mut failed,
    );
    let w_large = add(&pow_big(&from_u64(2), 20), &pow_big(&from_u64(2), 40));
    let (left, right) = coeff_pair(&w_large, &from_u64(1), 800);
    check(
        cmp(&left, &right) != Ordering::Greater,
        "W breaks the coefficient at (20,40)",
        &mut failed,
    );
    let (left, right) = coeff_pair(&w_b, &from_u64(1), 128);
    report_gt(&left, &right, "W meets the coefficient at (8,16)", &mut failed);

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
    }
}
