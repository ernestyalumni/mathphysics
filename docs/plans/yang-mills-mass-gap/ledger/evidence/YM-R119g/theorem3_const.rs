// Integer checks for the constant 24 and the doubling count in Theorem 3(a).
// Binaries are built in a scratch folder outside the repository.

fn main() {
    let mut failed: u32 = 0;

    // 7 doublings times 5 times 27/40.
    let num = 7u128 * 5 * 27;
    let product_ok = num == 945;
    println!("seven_five_twentyseven={num} product_ok={product_ok}");
    if !product_ok {
        failed += 1;
    }

    // 945/40 = 189/8 = 23.625.
    let fraction_ok = num * 8 == 189 * 40;
    println!("equals_189_over_8={fraction_ok}");
    if !fraction_ok {
        failed += 1;
    }

    // 23.625/(1-v) <= 24 iff v <= 1/64.
    // 24 - 189/8 = (192 - 189)/8 = 3/8, and 24 * (1/64) = 3/8.
    let threshold_ok = 24u128 * 8 == 192 && 192 - 189 == 3 && 3 * 64 == 24 * 8;
    println!("threshold_is_one_sixty_fourth={threshold_ok}");
    if !threshold_ok {
        failed += 1;
    }

    // m >= 32t and theta <= 1/2 give v <= 2^{-16}.
    let pow16 = 1u128 << 16;
    let power_ok = pow16 == 65536;
    let below_64 = pow16 > 64;
    println!("two_to_16={pow16} power_ok={power_ok} below_one_sixty_fourth={below_64}");
    if !power_ok || !below_64 {
        failed += 1;
    }

    // At v = 2^{-16}: (189/8) / (1 - 2^{-16}) <= 24
    // iff 189 * 65536 <= 24 * 8 * 65535
    // iff 63 * 65536 <= 64 * 65535, after dividing by 3.
    let left = 63u128 * pow16;
    let right = 64u128 * (pow16 - 1);
    let slack_ok = left < right;
    println!("slack_left={left} slack_right={right} strict={slack_ok}");
    if !slack_ok {
        failed += 1;
    }

    // (27/40) * 2^{-16} <= 1/5 iff 27 * 5 <= 40 * 2^{16}.
    let cost_num = 27u128 * 5;
    let cost_den = 40u128 * pow16;
    let cost_ok = cost_num <= cost_den;
    println!("below_one_fifth={cost_ok} num={cost_num} den={cost_den}");
    if !cost_ok {
        failed += 1;
    }

    // 2^j >= j+1 puts v^{2^j} under v^{j+1} for 0 <= v <= 1.
    let mut induction_ok = true;
    for j in 0u32..=40 {
        let pow = 1u128 << j;
        if pow < u128::from(j) + 1 {
            induction_ok = false;
        }
    }
    println!("dyadic_dominates_linear={induction_ok}");
    if !induction_ok {
        failed += 1;
    }

    // First three terms of the series at v = 1/N, N = 2^{16}:
    // (N^3 + N^2 + 1) / N^4  <=  1/(N-1) = v/(1-v)
    // iff (N^3 + N^2 + 1)(N-1) <= N^4
    // iff the gap N^2 - N + 1 is positive.
    let n = pow16;
    let n2 = n * n;
    let n4 = n2 * n2;
    let partial_num = n2 * n + n2 + 1;
    let gap = n4 - partial_num * (n - 1);
    let series_gap_ok = gap == n2 - n + 1 && gap > 0;
    println!("series_gap={gap} series_gap_ok={series_gap_ok}");
    if !series_gap_ok {
        failed += 1;
    }

    // Census of dyadic shapes. The shortest side has excess 0.
    // At scale j a side is doubled only when its excess is at least j+1.
    let mut max_count: u32 = 0;
    let mut saw_three = false;
    let mut saw_four = false;
    for e2 in 0u32..=6 {
        for e3 in e2..=6 {
            for e4 in e3..=6 {
                let excess = [0u32, e2, e3, e4];
                for j in 0u32..=6 {
                    let need = j + 1;
                    let mut cnt = 0u32;
                    for e in excess {
                        if e >= need {
                            cnt += 1;
                        }
                    }
                    if cnt > max_count {
                        max_count = cnt;
                    }
                    if cnt == 3 {
                        saw_three = true;
                    }
                    if cnt >= 4 {
                        saw_four = true;
                    }
                }
            }
        }
    }
    let count_ok = max_count == 3 && saw_three && !saw_four;
    println!(
        "max_doublings={max_count} attains_three={saw_three} attains_four={saw_four} count_ok={count_ok}"
    );
    if !count_ok {
        failed += 1;
    }

    // First scale: m = 32t, h = 16t, and the other sides of the halved box run up to 4h.
    let first_h = 16u32;
    let other_cap = 4u32;
    let scale_ok = first_h >= 1 && 32 >= 2 && other_cap * first_h == 64 && 2 * 32 == 64;
    println!("first_h_over_t={first_h} other_cap_in_h={other_cap} scale_ok={scale_ok}");
    if !scale_ok {
        failed += 1;
    }

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED count={failed}");
    }
}
