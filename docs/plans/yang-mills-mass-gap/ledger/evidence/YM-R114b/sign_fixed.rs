// Integer checks for the fixed-cost sign family.
//
// K = 33/32 and b = 1/1024. The vacuum weight is 1. The charged
// multiplicities are 1 and N. No floating point is used.
// Standard library only.
//
// Build and run from the repository root:
//   rustc -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R114b/sign_fixed.rs
//        -o build/sign_fixed
//   nice -n 19 build/sign_fixed

fn check(cond: bool, name: &str, failed: &mut u32) {
    if cond {
        println!("ok {name}");
    } else {
        *failed += 1;
        println!("FAIL {name}");
    }
}

fn main() {
    let mut failed: u32 = 0;

    // log(33/32) = log(1 + 1/32) < 1/32 < 1/19.
    check(19 < 32, "19 < 32", &mut failed);
    check(33 * 32 == 32 * 32 + 32, "33/32 = 1 + 1/32", &mut failed);

    // (1 + 1/1024)^2 < 33/32, cleared by 1024^2.
    let left_start: u128 = 1025 * 1025 * 32;
    let right_start: u128 = 33 * 1024 * 1024;
    check(left_start == 33_620_000, "1025^2 * 32 = 33620000", &mut failed);
    check(right_start == 34_603_008, "33 * 1024^2 = 34603008", &mut failed);
    check(left_start < right_start, "(1+b)^2 < K", &mut failed);

    // r_* = (1/32) * (1 + 1/1024) / 2 = 1025/65536.
    check(1024 * 32 == 32_768, "1024 * 32 = 32768", &mut failed);
    check(32_768 * 2 == 65_536, "32768 * 2 = 65536", &mut failed);
    check(961 + 64 == 1025, "961 + 64 = 1025", &mut failed);
    check(961 < 2048, "a_* < 1/32", &mut failed);

    // At a = 1/32 the review's lower bound exceeds K:
    // 1/32 > 1/1024 + 1/1024^2, cleared by 2^20.
    check(32_768 > 1024 + 1, "32768 > 1025", &mut failed);

    // f(a_*, 1) has numerator 66561^2 * 32 - 33 * (2^32 + 961^2 + 4096)
    // over 2^37. The factor 66561 is (1 + a_* + b) * 2^16.
    check(65_536 + 1025 == 66_561, "2^16 + 1025 = 66561", &mut failed);
    let sq: u128 = 66_561 * 66_561;
    let head: u128 = sq * 32;
    let tail: u128 = 33 * ((1u128 << 32) + 961 * 961 + 4096);
    check(head > tail, "floor numerator positive", &mut failed);
    let num = head - tail;
    check(num == 7_202_943, "floor numerator = 7202943", &mut failed);

    // For N = 1024 M^2 the second charged term at area n^2 is M,
    // because N * b = M^2.
    let samples: [u128; 4] = [1, 2, 80, 1_000_000];
    for m in samples {
        let mm = m.checked_mul(m).expect("M^2");
        let n = mm.checked_mul(1024).expect("N");
        check(n / 1024 == mm, &format!("N/1024 = M^2 at M={m}"), &mut failed);
    }

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
    }
}
