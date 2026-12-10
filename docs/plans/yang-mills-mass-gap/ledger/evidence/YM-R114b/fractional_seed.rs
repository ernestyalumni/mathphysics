// Integer checks for the weighted pair in Section 1 of the review of YM-R114.
// A_0 = 1 + 2^{-xy}, A_1 = 2^{-12}, n = 2. The charged weight is below 1.
// No floating point. Standard library only.

fn main() {
    let mut failed: u32 = 0;

    // r = A_1 / A_0(2,4) = 2^{-12} / (1 + 2^{-8}) = 1/4112.
    check(16 * 257 == 4112, "r = 1/4112", &mut failed);

    // e^kappa = Z(2,4)^2 / Z(4,4) = 4113^2 / (256 * 65553) = 5638923/5593856.
    let num = 4113u128 * 4113;
    let den = 256u128 * 65553;
    check(num == 16_916_769 && den == 16_781_568, "unreduced seed ratio", &mut failed);
    check(num == 3 * 5_638_923 && den == 3 * 5_593_856, "reduced seed ratio", &mut failed);

    // e^h = A_0(2,4)^2 / A_0(4,4) = 257^2 / 65537.
    check(257u128 * 257 == 66_049, "257^2", &mut failed);
    let h_num = 66_049u128 * 5_593_856;
    let h_den = 65_537u128 * 5_638_923;
    check(h_num <= h_den, "h <= kappa", &mut failed);

    // eta = e^kappa - 1 = 45067/5593856, and 0 < eta < 1/19.
    let eta_num = 5_638_923u128 - 5_593_856;
    check(eta_num == 45_067, "eta numerator", &mut failed);
    check(19 * eta_num < 5_593_856, "eta < 1/19", &mut failed);

    // 2r = 1/2056 < eta, hence 2r < eta(1+eta^2).
    check(2_056 * eta_num > 5_593_856, "2r < eta", &mut failed);

    // At (5,11), n=2, the numerical oriented bound is (333/200)*(55/4) = 18315/800 > 9.
    check(18_315 > 9 * 800, "oriented numerical bound > 9", &mut failed);

    // log 2 < 7/10, because the Taylor lower bound of e^7 exceeds 2^{10}.
    // sum_{k=0}^{16} 7^k / k!  > 1024, compared after clearing 16!.
    let f16 = fact_16();
    let mut term: u128 = 1;
    let mut sum: u128 = f16;
    for k in 1u128..=16 {
        term *= 7;
        let mut kf: u128 = 1;
        for j in 1u128..=k {
            kf *= j;
        }
        sum += term * (f16 / kf);
    }
    check(sum > 1024 * f16, "e^7 > 1024", &mut failed);

    // U(5,11) < 12 log 2 + 2^{-55} < 12*(7/10) + 1 = 94/10.
    // 94/10 < 18315/800, since 94*800 < 18315*10.
    check(94 * 800 < 18_315 * 10, "U below the oriented bound", &mut failed);

    // 18/5 - 9616/36100 = 601720/180500, and that fraction exceeds 333/100.
    check(
        601_720u128 * 100 - 333 * 180_500 == 65_500,
        "alpha certificate gap",
        &mut failed,
    );
    check(4 * 333 * 50 == 333 * 200, "4*(333/200)=333/50", &mut failed);

    if failed == 0 {
        println!("ALL CHECKS PASSED");
    } else {
        println!("A CHECK FAILED");
        println!("failures {failed}");
    }
}

fn fact_16() -> u128 {
    let mut f = 1u128;
    for k in 1u128..=16 {
        f *= k;
    }
    f
}

fn check(ok: bool, name: &str, failed: &mut u32) {
    if ok {
        println!("ok {name}");
    } else {
        println!("FAIL {name}");
        *failed += 1;
    }
}
