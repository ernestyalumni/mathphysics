// Exact checks for the volume-comparison constant and for the trace identity
// when the period equals the thickness. Integer arithmetic only.
// Binaries are built in a scratch folder outside the repository.

fn main() {
    let mut failed: u32 = 0;
    failed += constant_grid();
    failed += exp_fifth();
    failed += transfer_identity();
    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED count={failed}");
    }
}

fn constant_grid() -> u32 {
    // 4p/(1-p) <= 5p for p = k/1000 and 0 <= k <= 200.
    // For k > 0 the inequality is 4000 <= 5*(1000 - k), that is 5k <= 1000.
    let mut bad = 0u32;
    for k in 0u32..=200 {
        if 5 * k > 1000 {
            bad += 1;
            println!("const fail k={k}");
        }
    }
    // Equality at p = 1/5: both sides equal 1.
    let lhs = 4 * 200 / (1000 - 200);
    let rhs = 5 * 200 / 1000;
    println!("equality_at_one_fifth lhs={lhs} rhs={rhs}");
    if lhs != 1 || rhs != 1 {
        bad += 1;
    }
    println!("above_one_fifth_fails={}", 5 * 201 > 1000);
    if 5 * 201 <= 1000 {
        bad += 1;
    }
    bad
}

fn exp_fifth() -> u32 {
    // e^{1/5} < 5/4. Taylor sum through order 12, plus a geometric tail.
    // term_{k+1}/term_k = 1/(5(k+1)) <= 1/5, so the tail after term 12 is
    // strictly less than term_13 * 5/4.
    let mut fact13: u128 = 1;
    for k in 1u128..=13 {
        fact13 *= k;
    }
    let mut five12: u128 = 1;
    for _ in 0..12 {
        five12 *= 5;
    }
    let mut upper: u128 = 0;
    let mut kfact: u128 = 1;
    for k in 0u32..=12 {
        if k > 0 {
            kfact *= u128::from(k);
        }
        let mut five_rest: u128 = 1;
        for _ in 0..(12 - k) {
            five_rest *= 5;
        }
        upper += 4 * five_rest * (fact13 / kfact);
    }
    upper += 1;
    let den = 4 * five12 * fact13;
    let target = 5 * five12 * fact13;
    println!("exp_fifth_upper={upper}");
    println!("exp_fifth_den={den}");
    println!("five_quarters={target}");
    println!("exp_fifth_below={}", upper < target);
    if upper < target {
        0
    } else {
        1
    }
}

fn transition(a: usize, b: usize) -> i128 {
    // Positive symmetric weights, rows (10, 1) and (1, 1).
    if a == 0 && b == 0 {
        10
    } else {
        1
    }
}

fn enumerate(len: usize, window: usize, mode: u8) -> (i128, i128) {
    // Periodic sum of the weights, and the sum weighted by an observable.
    // mode 0: the state at site 1, scored +1 or -1. Requires len >= 2.
    // mode 1: 1 when the first step changes state, else 0.
    let mut z = 0i128;
    let mut num = 0i128;
    let ncfg = 1usize << len;
    for mask in 0..ncfg {
        let mut state = [0usize; 16];
        for i in 0..len {
            state[i] = (mask >> i) & 1;
        }
        let mut w = 1i128;
        for i in 0..len {
            let j = (i + 1) % len;
            w *= transition(state[i], state[j]);
        }
        z += w;
        let f = match mode {
            0 => {
                if state[window] == 0 {
                    1
                } else {
                    -1
                }
            }
            _ => {
                let next = if len == 1 { state[0] } else { state[1] };
                if state[0] != next {
                    1
                } else {
                    0
                }
            }
        };
        num += w * f;
    }
    (z, num)
}

fn transfer_identity() -> u32 {
    let mut bad = 0u32;
    // Thickness 2. f is the middle state, scored +1 or -1.
    // The open-slab matrix sums that state between the two ends.
    let mut k = [[0i128; 2]; 2];
    for a in 0..2 {
        for c in 0..2 {
            for b in 0..2 {
                let f = if b == 0 { 1 } else { -1 };
                k[a][c] += transition(a, b) * f * transition(b, c);
            }
        }
    }
    let tr_k = k[0][0] + k[1][1];
    let (z2, num2) = enumerate(2, 1, 0);
    println!("middle_period_2 Z={z2} num={num2} tr_k={tr_k}");
    if num2 != tr_k {
        bad += 1;
        println!("middle_period_2 mismatch");
    }
    let mut t2 = [[0i128; 2]; 2];
    for a in 0..2 {
        for c in 0..2 {
            for b in 0..2 {
                t2[a][c] += transition(a, b) * transition(b, c);
            }
        }
    }
    let mut prod = [[0i128; 2]; 2];
    for a in 0..2 {
        for c in 0..2 {
            for b in 0..2 {
                prod[a][c] += t2[a][b] * k[b][c];
            }
        }
    }
    let tr = prod[0][0] + prod[1][1];
    let (z4, num4) = enumerate(4, 1, 0);
    println!("middle_period_4 Z={z4} num={num4} tr={tr}");
    if num4 != tr {
        bad += 1;
        println!("middle_period_4 mismatch");
    }

    // Thickness 1. f is 1 when the single step changes state.
    // On a period of length 1 every step is a loop, so both sides vanish,
    // and the off-diagonal entries of K record that the observable is not zero.
    let mut k1 = [[0i128; 2]; 2];
    for a in 0..2 {
        for b in 0..2 {
            let f = if a != b { 1 } else { 0 };
            k1[a][b] = transition(a, b) * f;
        }
    }
    let tr1 = k1[0][0] + k1[1][1];
    let (z1, num1) = enumerate(1, 0, 1);
    println!(
        "step_period_1 Z={z1} num={num1} tr={tr1} off={}/{}",
        k1[0][1], k1[1][0]
    );
    if num1 != tr1 || k1[0][1] == 0 || k1[1][0] == 0 {
        bad += 1;
        println!("step_period_1 mismatch");
    }
    // The same observable on period 2, where a change of state is possible.
    // K is one step. Tr(T K) is the numerator.
    let mut tk = [[0i128; 2]; 2];
    for a in 0..2 {
        for c in 0..2 {
            for b in 0..2 {
                tk[a][c] += transition(a, b) * k1[b][c];
            }
        }
    }
    let tr_step = tk[0][0] + tk[1][1];
    let (z2s, num2s) = enumerate(2, 0, 1);
    println!("step_period_2 Z={z2s} num={num2s} tr={tr_step}");
    if num2s != tr_step {
        bad += 1;
        println!("step_period_2 mismatch");
    }
    bad
}
