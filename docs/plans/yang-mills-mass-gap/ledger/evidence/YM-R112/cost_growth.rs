// YM-R112: a check of Lemma 1 (growth of the doubling cost with the transverse sides) on two
// families of functions F = log Z of four side lengths that have the abstract structure used in
// the proof: in every direction Z is the trace of the powers of a nonnegative operator, and F is
// symmetric under permutations of the sides.
//
// Family A (gas):      Z(x) = prod_i (1 + u^{x_i})^{V / x_i},  V = x1 x2 x3 x4,  0 < u < 1.
// Family B (surfaces): Z(x) = R^V + 2 sum_{i<j} D^{x_i x_j},   integers 1 < R < D < R^2.
//
// For each family and each n, a, b it prints
//   Q(a,b) = 2 F(n, 2n, 2^{a+1} n, 2^{b+1} n) - F(2n, 2n, 2^{a+1} n, 2^{b+1} n)
// and the ratio of Q(a,b) to the bound (2^{a+1} - 1)(2^{b+1} - 1) Q(0,0) of the lemma, and it also
// checks the three facts the proof uses: nonnegative costs, the exchange identity, and
// monotonicity of a cost in its own side. Double precision with log-sum-exp; the quantities are
// far from cancellation except where stated in the output.
//
// Build and run:  rustc -O cost_growth.rs -o cost_growth && ./cost_growth

fn log_sum_exp(terms: &[f64]) -> f64 {
    let m = terms.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    m + terms.iter().map(|t| (t - m).exp()).sum::<f64>().ln()
}

fn f_gas(x: [f64; 4], u: f64) -> f64 {
    let v: f64 = x.iter().product();
    x.iter().map(|xi| (v / xi) * (u.powf(*xi)).ln_1p()).sum()
}

fn f_surface(x: [f64; 4], r: f64, d: f64) -> f64 {
    let v: f64 = x.iter().product();
    let mut terms = vec![v * r.ln()];
    for i in 0..4 {
        for j in (i + 1)..4 {
            terms.push(2f64.ln() + x[i] * x[j] * d.ln());
        }
    }
    log_sum_exp(&terms)
}

fn doubled(x: [f64; 4], i: usize) -> [f64; 4] {
    let mut y = x;
    y[i] *= 2.0;
    y
}

fn cost(f: &dyn Fn([f64; 4]) -> f64, x: [f64; 4], i: usize) -> f64 {
    2.0 * f(x) - f(doubled(x, i))
}

fn run(name: &str, f: &dyn Fn([f64; 4]) -> f64, ns: &[f64]) -> (f64, f64) {
    let mut worst_ratio: f64 = 0.0;
    let mut worst_fact: f64 = 0.0; // largest violation of the three facts, should stay at rounding level
    println!("== {}", name);
    println!("{:>4} {:>2} {:>2} {:>14} {:>14} {:>8}", "n", "a", "b", "Q(a,b)", "bound", "ratio");
    for &n in ns {
        let q00 = cost(f, [n, 2.0 * n, 2.0 * n, 2.0 * n], 0);
        for a in 0..5u32 {
            for b in 0..5u32 {
                let l3 = 2f64.powi(a as i32 + 1) * n;
                let l4 = 2f64.powi(b as i32 + 1) * n;
                let x = [n, 2.0 * n, l3, l4];
                let q = cost(f, x, 0);
                let bound = (2f64.powi(a as i32 + 1) - 1.0) * (2f64.powi(b as i32 + 1) - 1.0) * q00;
                let ratio = if bound > 0.0 { q / bound } else { 0.0 };
                if q00 > 1e-12 {
                    worst_ratio = worst_ratio.max(ratio);
                }
                if a == b || (a == 0) || (b == 0) {
                    println!("{:>4} {:>2} {:>2} {:>14.6e} {:>14.6e} {:>8.4}", n, a, b, q, bound, ratio);
                }
                // the three facts, at this box, relative to the size of the numbers involved
                let scale = f(x).abs().max(1.0);
                for i in 0..4 {
                    let pi = cost(f, x, i);
                    worst_fact = worst_fact.max((-pi) / scale); // nonnegativity
                    let mono = cost(f, doubled(x, i), i) - pi; // must be <= 0
                    worst_fact = worst_fact.max(mono / scale);
                    for j in 0..4 {
                        if i != j {
                            let lhs = cost(f, doubled(x, j), i);
                            let rhs = 2.0 * pi - 2.0 * cost(f, x, j) + cost(f, doubled(x, i), j);
                            worst_fact = worst_fact.max((lhs - rhs).abs() / scale);
                        }
                    }
                }
            }
        }
    }
    println!("largest ratio Q/bound (cases with Q(0,0) > 1e-12): {:.6}", worst_ratio);
    println!("largest relative violation of the three facts: {:.3e}", worst_fact);
    (worst_ratio, worst_fact)
}

fn main() {
    let mut ok = true;
    for &u in &[0.9f64, 0.5, 0.1] {
        let f = move |x: [f64; 4]| f_gas(x, u);
        let (r, v) = run(&format!("family A (gas), u = {}", u), &f, &[1.0, 2.0, 4.0]);
        ok &= r <= 1.0 + 1e-9 && v <= 1e-9;
    }
    for &(r0, d0) in &[(4.0f64, 8.0f64), (100.0, 1000.0), (2.0, 3.0)] {
        let f = move |x: [f64; 4]| f_surface(x, r0, d0);
        let (r, v) = run(&format!("family B (surfaces), R = {}, D = {}", r0, d0), &f, &[1.0, 2.0]);
        ok &= r <= 1.0 + 1e-9 && v <= 1e-9;
    }
    println!("{}", if ok { "ALL CHECKS PASSED" } else { "A CHECK FAILED" });
}
