// Integer readings of four edges in the YM-A05 audit.
// No Wilson integral is evaluated. Standard library only.

fn fail(msg: &str) -> ! {
    println!("A CHECK FAILED: {msg}");
    std::process::exit(1);
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a.abs()
}

fn nat_dims(x: i64) -> i64 {
    x.max(1)
}

fn main() {
    if 1 * 4 != 2 * 2 {
        fail("1/(2*2) is not 1/4");
    }
    println!("gate 1/(2*2) = 1/4 by 1*4 = 2*2");
    if 4 > 2 * 2 {
        fail("boundary c1");
    }
    println!("at c1 = 2 the start is 1/4");
    if 6 <= 4 {
        fail("c1 = 3");
    }
    println!("at c1 = 3 the start 1/6 is below 1/4 because 6 > 4");

    let mut fact: u128 = 1;
    let mut pow3: u128 = 1;
    for k in 1u32..=12 {
        fact = fact.checked_mul(k as u128).expect("factorial");
        if k >= 2 {
            if k > 2 {
                pow3 = pow3.checked_mul(3).expect("power");
            }
            let bound = 2 * pow3;
            let equal = fact == bound;
            println!("factorial k={k} value={fact} bound={bound} equal={equal}");
            if fact < bound {
                fail("factorial below the bound");
            }
            if equal != (k == 2 || k == 3) {
                fail("equality locus");
            }
        }
    }
    if 24 <= 2 * 9 {
        fail("base of the strict step");
    }
    if 5 <= 3 {
        fail("induction multiplier");
    }
    println!("strict step: 24 > 18, and for k >= 4 the multiplier k+1 is at least 5, which exceeds 3");

    // sum_{j >= 2} (1/12)^j = (1/144) / (11/12) = 12/(144*11) = 1/132.
    if 12 * 132 != 144 * 11 {
        fail("geometric square");
    }
    // (1/32) * (1/132) = 1/4224.
    if 32 * 132 != 4224 {
        fail("tail value");
    }
    println!("geometric tail from degree 4 equals 1/4224");

    let partial = 384 + 96 + 12 + 1;
    if partial != 493 {
        fail("partial numerator");
    }
    println!("sum through degree 3 is 493/384");
    if 384 * 11 != 4224 {
        fail("common denominator");
    }
    let lifted = partial * 11 + 1;
    if lifted != 5424 {
        fail("majorant numerator");
    }
    let g = gcd(lifted, 4224);
    if lifted / g != 113 || 4224 / g != 88 {
        fail("reduced majorant");
    }
    println!("493/384 + 1/4224 = 113/88");
    if 113 - 88 != 25 {
        fail("excess");
    }
    if 25 >= 88 {
        fail("25/88 is not below 1");
    }
    println!("113/88 - 1 = 25/88 < 1, so exp(1/4) - 1 < 1");
    if 1 * 88 <= 25 {
        fail("unit defect");
    }
    println!("at n = 0 the power r^0 equals 1, and 1 is not at most a number below 25/88");

    if nat_dims(0) != 1 {
        fail("zero coordinate");
    }
    for t in 1..=8 {
        if nat_dims(t) != t {
            fail("positive coordinate");
        }
        println!("natDims t={t} reads {t}");
    }
    println!("natDims sends 0 to 1 and leaves 1..=8 fixed");

    if 2 * 22 != 44 {
        fail("denominators");
    }
    let half_cross_left = 2 * 2025;
    let half_cross_right = 4 * 45;
    if half_cross_left == half_cross_right {
        fail("the two printed forms agree");
    }
    println!("2*22 = 44; the unsquared form 2/45 and the squared form 4/2025 differ ({half_cross_left} against {half_cross_right})");

    for k in 0..4u32 {
        for n in [1i64, 3] {
            let cube = (1i64 << k) * n;
            let transverse = 2 * cube;
            if transverse == cube {
                fail("transverse side collapsed");
            }
            if transverse != (1i64 << (k + 1)) * n {
                fail("product");
            }
            println!("sides k={k} n={n} cube={cube} transverse={transverse}");
        }
    }

    let length = 3i64;
    let denominator = 2i64;
    let argument = length * denominator;
    if argument == length {
        fail("product collapsed");
    }
    println!("displayed product 3*2 = {argument}");

    println!("ALL CHECKS PASSED");
}
