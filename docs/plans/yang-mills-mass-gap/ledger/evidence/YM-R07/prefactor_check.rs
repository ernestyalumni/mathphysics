// Compare the two opened forms of the SU(2) Wilson-loop bound.
// Kovacs: (1-r)^f
// Kanazawa: 2 * ((1-r)/2)^f
// Identity claimed: the second equals 2^(1-f) times the first, for 0<r<1 and 0<f<=1.

fn main() {
    let mut failed = false;
    let rs = [1e-8_f64, 0.01, 0.5, 0.9, 1.0 - 1e-12];
    let fs = [1e-6_f64, 0.25, 0.5, 0.75, 1.0];
    for &r in &rs {
        for &f in &fs {
            let base = 1.0 - r;
            let kovacs = base.powf(f);
            let kanazawa = 2.0 * (base / 2.0).powf(f);
            let predicted = 2.0_f64.powf(1.0 - f) * kovacs;
            let err = (kanazawa - predicted).abs();
            let at_full_plane = if (f - 1.0).abs() < 1e-15 {
                (kanazawa - kovacs).abs()
            } else {
                0.0
            };
            println!(
                "r={:.12} f={:.6} kovacs={:.12e} kanazawa={:.12e} ratio={:.12} id_err={:.3e} full_plane_diff={:.3e}",
                r,
                f,
                kovacs,
                kanazawa,
                kanazawa / kovacs,
                err,
                at_full_plane
            );
            if err > 1e-9 * predicted.max(1.0) {
                failed = true;
            }
            if (f - 1.0).abs() < 1e-15 && at_full_plane > 1e-9 {
                failed = true;
            }
            if kanazawa + 1e-15 < kovacs {
                failed = true;
            }
        }
    }
    // Endpoints stated in the note.
    let r = 0.0_f64;
    let f = 0.5_f64;
    let kovacs = (1.0 - r).powf(f);
    let kanazawa = 2.0 * ((1.0 - r) / 2.0).powf(f);
    println!("r=0 f=1/2 kovacs={:.12} kanazawa={:.12}", kovacs, kanazawa);
    if (kovacs - 1.0).abs() > 1e-12 || (kanazawa - 2.0_f64.sqrt()).abs() > 1e-12 {
        failed = true;
    }
    if failed {
        println!("A CHECK FAILED");
    } else {
        println!("ALL CHECKS PASSED");
    }
}
