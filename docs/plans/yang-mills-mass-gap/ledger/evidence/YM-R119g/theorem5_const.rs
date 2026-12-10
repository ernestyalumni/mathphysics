// Integer checks for the constants in the clustering bound of Theorem 5.
// Binaries are built in a scratch folder outside the repository.
// The worst cost used below is p = 1/40. The threshold 1/19 is a different number.

fn main() {
    let mut failed: u32 = 0;

    // p <= 1/40 gives 40(1-p) >= 39 >= 1, so p/(1-p) <= theta^{h/t}.
    let gate = 40u32 * 39 >= 40;
    println!("forty_times_one_minus_p_at_least_one={gate}");
    if !gate {
        failed += 1;
    }

    // eta = 2p/(1-p) <= theta^{h/t} / (20(1-p)).
    // At p = 1/40, 20(1-p) = 20*39/40 = 39/2 = 19.5 > 19.
    let num = 20u32 * 39;
    let den = 19u32 * 40;
    let nineteen = num > den && num * 2 == 39 * 40;
    println!("twenty_times_complement={num} nineteen_times_forty={den} strict_over_19={nineteen}");
    if !nineteen {
        failed += 1;
    }

    // The same comparison fails at p = 1/19: 20(1-1/19) = 360/19 < 19.
    let thin_num = 20u32 * 18;
    let thin_den = 19u32 * 19;
    let fails_at_one_nineteenth = thin_num < thin_den;
    println!(
        "at_one_nineteenth_num={thin_num} den={thin_den} nineteen_fails={fails_at_one_nineteenth}"
    );
    if !fails_at_one_nineteenth {
        failed += 1;
    }

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED count={failed}");
    }
}
