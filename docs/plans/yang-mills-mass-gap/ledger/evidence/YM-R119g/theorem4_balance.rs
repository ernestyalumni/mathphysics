// Integer checks for Theorem 4 and for the constant in Remark (1).
// Binaries are built in a scratch folder outside the repository.
// Logarithms are natural. At theta = 1/2 one has u = log 2, so a
// quotient of exponents is an integer when both are multiples of u.

fn main() {
    let mut failed: u32 = 0;

    // L/t = 2^{k+4} and (L/2)/t = 2^{k+3}. For k >= 1 the cube meets 32t.
    let mut powers_ok = true;
    for k in 1u32..=20 {
        let half = 1u128 << (k + 3);
        let full = 1u128 << (k + 4);
        if full != half * 2 || full < 32 {
            powers_ok = false;
        }
    }
    println!("cube_powers_ok={powers_ok}");
    if !powers_ok {
        failed += 1;
    }

    // 16 from Corollary 4(c), times 2 from log(lambda^2), is 32.
    // 16 times 9/8 is 18, the constant named in Remark (1).
    let thirty_two = 16u32 * 2 == 32;
    let eighteen = 16u32 * 9 == 18 * 8;
    println!("balance_is_32={thirty_two} remark_is_18={eighteen}");
    if !thirty_two || !eighteen {
        failed += 1;
    }

    // X = 2^{32}, theta = 1/2, eta = u^2/18.
    // The error demands lambda >= X / (9 * 32) = 2^{32}/288.
    // The coefficient log A <= (9/8) log X demands lambda^2 <= 2^{37}.
    let x = 1u128 << 32;
    let floor_18 = x / 288;
    let max_sq_18 = 1u128 << 37;
    let remark_misses = floor_18 * floor_18 > max_sq_18;
    println!(
        "lambda_floor_18={floor_18} max_sq_18={max_sq_18} remark_misses={remark_misses}"
    );
    if !remark_misses {
        failed += 1;
    }

    // Same X, eta = u^2/32, lambda = 2^{23}.
    // A = lambda^2 / 2 = 2^{45}, so log A = 45 u and 2 log X = 64 u.
    // Both the error u*lambda/2 and the target (u^2/32) X / log X equal 2^{22} u.
    let lambda_32 = 1u128 << 23;
    let log_a = 45u32;
    let two_log_x = 64u32;
    let error_units = lambda_32 / 2;
    let target_units = x / (32 * 32);
    let balance_meets = log_a < two_log_x && error_units == target_units && target_units == (1u128 << 22);
    println!(
        "lambda_32={lambda_32} logA_over_u={log_a} two_logX_over_u={two_log_x} error_over_u={error_units} target_over_u={target_units} balance_meets={balance_meets}"
    );
    if !balance_meets {
        failed += 1;
    }

    // The prefactors 3 and 24 remain after the exponents match.
    let prefactor = 3u32 + 24;
    println!("prefactor_sum={prefactor}");
    if prefactor != 27 {
        failed += 1;
    }

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED count={failed}");
    }
}
