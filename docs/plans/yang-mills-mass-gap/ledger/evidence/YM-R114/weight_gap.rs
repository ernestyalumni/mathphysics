// Edge readings for the YM-R114 hostile re-read.
// A weight below 1 can make the defect and the doubling cost negative.
// The fraction checks confirm constants that the re-read did not change.
// Standard library only. No Wilson integral.

fn fail(msg: &str) -> ! {
    println!("A CHECK FAILED: {msg}");
    std::process::exit(1);
}

fn main() {
    // One eigenvalue 1 with weight 1/2: S(t) = 1/2.
    // S(t) < lambda_max^t, so the defect log S(t) - t log lambda_max is negative.
    if 1 * 1 <= 2 * 1 {
        // 1/2 < 1. The comparison S >= lambda^t fails.
    } else {
        fail("half weight is not below the pure exponential");
    }
    println!("weight 1/2: S = 1/2 < 1 = lambda^t, so the defect is negative");

    // S(t)^2 = 1/4 < 1/2 = S(2t), so 2 log S(t) - log S(2t) is negative.
    if 1 * 2 >= 4 * 1 {
        fail("half-weight square");
    }
    println!("weight 1/2: S(t)^2 = 1/4 < 1/2 = S(2t), so the doubling cost is negative");

    // At equal sides the comparison asks U >= U - defect, hence defect >= 0.
    // For this weight the two partition values give defect with the sign of log(1/2).
    println!("equal sides: the comparison U >= U - defect is the inequality defect >= 0");

    // Weight 1 on one eigenvalue: S(t) = S(2t) = 1, and the cost is zero.
    if 1 * 1 != 1 {
        fail("unit weight");
    }
    println!("weight 1: S(t)^2 = S(2t), so the doubling cost is zero");

    // 4 * (333/200) = 333/50.
    if 4 * 333 * 50 != 333 * 200 {
        fail("additive constant");
    }
    println!("4*(333/200) = 333/50");

    // c/2 with c > 356/100 gives a coefficient above 178/100.
    if 356 * 100 != 178 * 200 {
        fail("area coefficient");
    }
    println!("356/200 = 178/100");

    // 89/200 > 11/25.
    if 89 * 25 <= 11 * 200 {
        fail("logarithm coefficient");
    }
    println!("89/200 > 11/25");

    if 19 > 22 {
        fail("tube gate");
    }
    println!("1/22 <= 1/19");

    // (838/100)/45 <= 3/16.
    if 838 * 16 > 3 * 100 * 45 {
        fail("terminal majorant");
    }
    println!("(838/100)/45 <= 3/16");

    // (5/8)*(838/100)^2 <= 44.
    let square = 838i64 * 838;
    if 5 * square > 44 * 8 * 100 * 100 {
        fail("terminal square");
    }
    println!("(5/8)*(838/100)^2 <= 44");

    // w = 1/2: (1+w)^3 - (1+6w+w^2) = w(w-1)(w+3) = -7/8.
    // Numerators over 8: (3/2)^3 = 27/8, 1+3+1/4 = 34/8.
    if 27 - 34 != -7 {
        fail("cubic difference");
    }
    // w(w-1)(w+3) = (1/2)*(-1/2)*(7/2) = -7/8.
    if 1 * -1 * 7 != -7 {
        fail("factorization");
    }
    println!("at w=1/2 the cubic difference is -7/8, so comparison (1) is strict");

    // Loss 5/19 + (29/25)/19^2 = 9616/36100, and 18/5 minus that exceeds 333/100.
    let loss_num = 5 * 25 * 361 + 29 * 19;
    let loss_den = 19 * 25 * 361;
    if loss_den != 9025 * 19 {
        fail("loss denominator");
    }
    if loss_num != 2404 * 19 {
        fail("loss numerator");
    }
    // 2404/9025 = 9616/36100.
    if 2404 * 4 != 9616 || 9025 * 4 != 36100 {
        fail("loss reduction");
    }
    // 18/5 = 129960/36100, and 129960 - 9616 = 120344.
    if 36100 % 5 != 0 || 18 * (36100 / 5) != 129960 {
        fail("fifth");
    }
    if 129960 - 9616 != 120344 {
        fail("unreduced difference");
    }
    if 120344 * 5 != 601720 || 36100 * 5 != 180500 {
        fail("reduced difference");
    }
    if 601720 * 100 <= 333 * 180500 {
        fail("alpha floor");
    }
    println!("18/5 - 9616/36100 = 601720/180500 > 333/100");

    println!("ALL CHECKS PASSED");
}
