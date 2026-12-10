// YM-R114, question 3, the gate in the proof of Lemma 2 of YM-R112.
//
// That proof enlarges three sides and then invokes the contraction (S), which
// requires the cost to be at most 1/9. The factors 2.01, 4.05, 8.22 and the
// constant 40 are for a cost at most 1/80. This program checks the same map
//   phi(E) = 2 E + (29/50) E^2
// at E = 1/45 and at E = 1/80, with exact nonnegative fractions.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114/november_gate.rs
//        -o grok-desk/build/november_gate
//   nice -n 19 grok-desk/build/november_gate

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn reduce(n: u128, d: u128) -> (u128, u128) {
    let g = gcd(n, d);
    (n / g, d / g)
}

/// phi(n/d) = 2 n/d + (29/50) (n/d)^2 = (100 d n + 29 n^2) / (50 d^2).
fn phi(n: u128, d: u128) -> (u128, u128) {
    let num = 100 * d * n + 29 * n * n;
    let den = 50 * d * d;
    reduce(num, den)
}

/// Product of two u128 values as a 256-bit integer (high, low).
fn mul256(a: u128, b: u128) -> (u128, u128) {
    let mask = (1u128 << 64) - 1;
    let (a0, a1) = (a & mask, a >> 64);
    let (b0, b1) = (b & mask, b >> 64);
    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;
    let mid = (p00 >> 64) + (p01 & mask) + (p10 & mask);
    let lo = (p00 & mask) | ((mid & mask) << 64);
    let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
    (hi, lo)
}

fn prod_leq(a: u128, b: u128, c: u128, d: u128) -> bool {
    let (h1, l1) = mul256(a, b);
    let (h2, l2) = mul256(c, d);
    (h1, l1) <= (h2, l2)
}

fn leq(n1: u128, d1: u128, n2: u128, d2: u128) -> bool {
    prod_leq(n1, d2, n2, d1)
}

/// Multiply a 256-bit value (h, l) by a small m. Panics if the product needs 384 bits.
fn scale256(h: u128, l: u128, m: u128) -> (u128, u128) {
    let (ph, pl) = mul256(l, m);
    let (qh, ql) = mul256(h, m);
    assert!(qh == 0, "scale overflow");
    let (high, carry) = ql.overflowing_add(ph);
    assert!(!carry, "scale carry");
    (high, pl)
}

fn scale_leq(h1: u128, l1: u128, m1: u128, h2: u128, l2: u128, m2: u128) -> bool {
    scale256(h1, l1, m1) <= scale256(h2, l2, m2)
}

fn show(label: &str, n: u128, d: u128) {
    println!("{} = {}/{} = {:.8}", label, n, d, n as f64 / d as f64);
}

fn main() {
    let mut failures = 0;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };

    // Threshold 1/80: three enlargements stay at most 1/9, and (29/50) of the
    // square is at most 40 E^2. This is the bookkeeping YM-R112 uses.
    let mut e = (1u128, 80u128);
    show("E80", e.0, e.1);
    for step in 1..=3 {
        e = phi(e.0, e.1);
        show(&format!("phi^{}(1/80)", step), e.0, e.1);
    }
    check("three enlargements at 1/80 stay <= 1/9", leq(e.0, e.1, 1, 9));
    // (29/50) e^2 <= 40*(1/80)^2 = 1/160, i.e. 4640 e_n^2 <= 50 e_d^2.
    let (hn, ln) = mul256(e.0, e.0);
    let (hd, ld) = mul256(e.1, e.1);
    let quad_ok = scale_leq(hn, ln, 4640, hd, ld, 50);
    println!("(29/50) phi^3(1/80)^2 <= 1/160 by 256-bit comparison: {}", quad_ok);
    check("quadratic at 1/80 is <= 1/160", quad_ok);

    // Threshold 1/45.
    let mut f = (1u128, 45u128);
    show("E45", f.0, f.1);
    let mut gates = Vec::new();
    for step in 1..=3 {
        f = phi(f.0, f.1);
        show(&format!("phi^{}(1/45)", step), f.0, f.1);
        gates.push(f);
    }
    check(
        "two enlargements at 1/45 stay <= 1/9",
        leq(gates[1].0, gates[1].1, 1, 9),
    );
    check(
        "three enlargements at 1/45 exceed 1/9",
        !leq(gates[2].0, gates[2].1, 1, 9),
    );

    // After two enlargements, (S) would give (29/50) phi^2(1/45)^2.
    let e2 = gates[1];
    let (tn, td) = reduce(29 * e2.0 * e2.0, 50 * e2.1 * e2.1);
    show("(29/50) phi^2(1/45)^2", tn, td);
    // 44 * (1/45)^2 = 44/2025.
    check(
        "that quadratic is <= 44/2025",
        leq(tn, td, 44, 2025),
    );
    check("44/2025 < 1/45", leq(44, 2025, 1, 45) && 44 * 45 < 2025);

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} items)", failures);
    }
}
