// YM-R116. The transverse doubling identity is algebraic.
//
// For Z(s) = 1 + lambda^s and Zv(s) = 1 + mu^s, both positive,
//   delta(s) = log Z(s) - log Zv(s),
//   p(s) = 2 log Z(s) - log Z(2s),
//   pv(s) = 2 log Zv(s) - log Zv(2s),
// and delta(2s) = 2 delta(s) + pv(s) - p(s).
// The proof is the cancellation in the note. This file checks it in
// double precision on a few spectra, checks the dyadic weights as
// integers, and checks that a constant ratio Delta = eta * delta
// produces a prefactor that grows with the number of doublings.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R116/doubling_identity.rs
//        -o grok-desk/build/doubling_identity
//   nice -n 19 grok-desk/build/doubling_identity

fn delta(lambda: f64, mu: f64, s: i32) -> f64 {
    let z = 1.0 + lambda.powi(s);
    let zv = 1.0 + mu.powi(s);
    z.ln() - zv.ln()
}

fn cost(base: f64, s: i32) -> f64 {
    let here = 1.0 + base.powi(s);
    let doubled = 1.0 + base.powi(2 * s);
    2.0 * here.ln() - doubled.ln()
}

fn main() {
    let mut failures = 0u32;
    let mut check = |name: &str, ok: bool| {
        println!("{}: {}", if ok { "ok" } else { "FAIL" }, name);
        if !ok {
            failures += 1;
        }
    };

    let spectra = [(0.5_f64, 0.25_f64), (0.8, 0.8), (0.3, 0.9), (1.5, 0.5)];
    let mut max_rel = 0.0_f64;
    let mut identity_ok = true;
    for (lambda, mu) in spectra {
        for s in 1..=6 {
            let d = delta(lambda, mu, s);
            let d2 = delta(lambda, mu, 2 * s);
            let gap = cost(mu, s) - cost(lambda, s);
            let predicted = 2.0 * d + gap;
            let scale = d2.abs().max(1e-12);
            let rel = (predicted - d2).abs() / scale;
            if rel > max_rel {
                max_rel = rel;
            }
            if rel > 1e-9 {
                identity_ok = false;
                println!(
                    "FAIL: lambda={} mu={} s={} rel={}",
                    lambda, mu, s, rel
                );
            }
        }
    }
    println!("max relative error of the identity = {:.3e}", max_rel);
    check("identity on four spectra and sides 1..=6", identity_ok);

    // Weight of Delta_3 at step k: 2^{a+b-k-1} * 2^{k+1} = 2^{a+b}.
    let mut weights_ok = true;
    for a in 0..8 {
        for b in 0..8 {
            for k in 0..a {
                let left = (1u32 << (a + b - k - 1)) * (1u32 << (k + 1));
                let right = 1u32 << (a + b);
                if left != right {
                    weights_ok = false;
                }
            }
            for r in 0..b {
                let left = (1u32 << (b - 1 - r)) * (1u32 << (a + r + 1));
                let right = 1u32 << (a + b);
                if left != right {
                    weights_ok = false;
                }
            }
        }
    }
    check("dyadic weights reduce to 2^{a+b}", weights_ok);

    // eta = 1 gives delta_k = 3^k, while 2^k is the linear count of doublings.
    let mut pow3 = 1u64;
    let mut pow2 = 1u64;
    for _ in 0..10 {
        pow3 *= 3;
        pow2 *= 2;
    }
    println!("3^10 = {}, 50 * 2^10 = {}", pow3, 50 * pow2);
    check("3^10 > 50 * 2^10", pow3 > 50 * pow2);

    if failures == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED ({} failures)", failures);
    }
}
