// Cross products for bounds uniform over 0 < r <= 1/300.
fn main() {
    let inv_x = 300_u128.pow(2);
    let inv_r4 = inv_x.pow(2);
    // B at cost 1/200 uses y <= 1/199. F uses exp(v) <= 1/(1-v).
    assert!(300 * (199_u128.pow(2) + 1) < 2 * 199_u128.pow(3));
    assert!(100 * 5000 < 102 * (5000 - 68));

    // After the plane step S <= (102/100) r^4.
    let full = 100 * inv_r4;
    let remaining = full - 102;
    assert!(204 * full < 205 * remaining);
    assert!(102 * full < 103 * remaining);
    // Thus the maximum and mean deficits in logarithmic units are bounded
    // by (205/100) r^4 and (103/100) r^4, respectively.
    let q_sq_num = 1001_u128.pow(2);
    let q_sq_den = 1000_u128.pow(2);
    assert!(205 * 1000 < 100 * inv_x); // x + 2.05 x^2 < 1.001 x
    assert!(4 * (205 * q_sq_den + 30 * q_sq_num) < 941 * q_sq_den);
    assert!(941 * 1000 < 100 * inv_x); // x + 9.41 x^2 < 1.001 x
    assert!(9 * 1001 < 1000 * inv_x); // both transverse gates
    let mean_num = 16 * 103 * q_sq_den + 600 * q_sq_num;
    let mean_den = 100 * q_sq_den;
    assert!(mean_num < 23 * mean_den);
    assert!(23 * inv_r4 < 24 * (inv_r4 - 23));
    assert!(24 < 27);
    println!("After both extensions: mean(delta)/r^4 <= {mean_num}/{mean_den} < 23");
    println!("Charged ratio at new widths: S < 24 r^4 < 27 r^4");
    println!("ALL CHECKS PASSED");
}
