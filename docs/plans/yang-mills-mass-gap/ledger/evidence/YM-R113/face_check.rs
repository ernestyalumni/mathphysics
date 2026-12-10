// The exponent 4^m c f equals c IJ / (2 n^2) only when the face area
// is |B_m| = 2 * 4^m * n^2. On the square of side L = 2^(m+1) n the
// same 4^m gives c IJ / (4 n^2). Equal area does not determine the
// side pair of B_m. Integer arithmetic only.

fn fail(msg: &str) -> ! {
    println!("A CHECK FAILED: {msg}");
    std::process::exit(1);
}

fn main() {
    for m in 0u32..8 {
        for n in 1u32..6 {
            let four_m = 4u64.pow(m);
            let n2 = (n as u64) * (n as u64);
            let area_b = 2 * four_m * n2;
            let side_a = (1u64 << m) * (n as u64);
            let side_b = (1u64 << (m + 1)) * (n as u64);
            if side_a * side_b != area_b {
                fail("B_m sides");
            }
            let l = (1u64 << (m + 1)) * (n as u64);
            let area_l = l * l;
            if area_l != 2 * area_b {
                fail("square area");
            }
            // 4^m / area_b = 1 / (2 n^2), so 4^m * 2 n^2 = area_b.
            if four_m * 2 * n2 != area_b {
                fail("tube exponent");
            }
            // 4^m / area_l = 1 / (4 n^2), so 4^m * 4 n^2 = area_l.
            if four_m * 4 * n2 != area_l {
                fail("square exponent");
            }
            if area_b == area_l {
                fail("areas coincide");
            }
        }
    }
    println!("check faces: tube exponent 1/(2 n^2), square exponent 1/(4 n^2), areas differ");

    // m = 0, n = 6: area 72. The B_m sides are 6 and 12. The pair 8 and 9
    // has the same product and is not that pair.
    let area = 6u64 * 12;
    if area != 8 * 9 {
        fail("shared product");
    }
    let b_pair = (6u64, 12u64);
    let other = (8u64, 9u64);
    if b_pair == other || (b_pair.1, b_pair.0) == other {
        fail("pairs should differ");
    }
    println!("check sides: area 72 is both 6*12 and 8*9, and only 6*12 is B_0 at n=6");

    // 9 and 8 separate the squares of the two prefactors. They do not
    // put those prefactors on one loop.
    if 9u32 == 8 {
        fail("prefactor squares");
    }
    println!("check squares: 9 is not 8");

    println!("ALL CHECKS PASSED");
}
