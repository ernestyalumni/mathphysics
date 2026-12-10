// A vanishing trace does not force the next even power to vanish
// unless the eigenvalues are nonnegative. Also 259^2 > 65539.
// Standard library only.

fn fail(msg: &str) -> ! {
    println!("A CHECK FAILED: {msg}");
    std::process::exit(1);
}

fn mul(a: [[i64; 2]; 2], b: [[i64; 2]; 2]) -> [[i64; 2]; 2] {
    let mut c = [[0i64; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j];
        }
    }
    c
}

fn trace(a: [[i64; 2]; 2]) -> i64 {
    a[0][0] + a[1][1]
}

fn main() {
    // Rows (1, 1) and (-1, 1). Eigenvalues 1±i.
    let m = [[1i64, 1], [-1, 1]];
    let m2 = mul(m, m);
    if m2 != [[0, 2], [-2, 0]] || trace(m2) != 0 {
        fail("square");
    }
    let m4 = mul(m2, m2);
    if m4 != [[-4, 0], [0, -4]] || trace(m4) != -8 {
        fail("fourth");
    }
    println!("matrix rows (1, 1), (-1, 1): Tr(M^2) = 0 and Tr(M^4) = -8");

    for a in 0i64..=5 {
        for b in 0..=5 {
            let square_sum = a * a + b * b;
            let fourth_sum = a * a * a * a + b * b * b * b;
            if square_sum == 0 && fourth_sum != 0 {
                fail("nonnegative pair");
            }
            if square_sum == 0 && (a != 0 || b != 0) {
                fail("only zero");
            }
        }
    }
    println!("on nonnegative integers through 5, a vanishing sum of squares is only (0, 0)");

    let z_small = 259i64;
    let z_large = 65539i64;
    let square = z_small * z_small;
    if square != 67081 || square <= z_large {
        fail("sign of kappa");
    }
    println!("259^2 = {square} > {z_large}, so the counter-model cost is positive");

    println!("ALL CHECKS PASSED");
}