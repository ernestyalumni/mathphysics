// Finite check of the plateau free energy used in the YM-A05 bridge.
// F_t,c equals c when every side is at most t, and equals 0 otherwise.
// Costs are integers. The comparison with 1/9 is 9*p <= 1.

fn plateau(t: i64, c: i64, x: [i64; 4]) -> i64 {
    if x.iter().all(|&s| s <= t) { c } else { 0 }
}

fn zero(_x: [i64; 4]) -> i64 {
    0
}

fn constant(x: [i64; 4]) -> i64 {
    let _ = x;
    5
}

fn cost(f: &dyn Fn([i64; 4]) -> i64, x: [i64; 4], dir: usize) -> i64 {
    let mut y = x;
    y[dir] = y[dir].saturating_mul(2);
    2 * f(x) - f(y)
}

fn transposed(x: [i64; 4], i: usize, j: usize) -> [i64; 4] {
    let mut y = x;
    y.swap(i, j);
    y
}

struct Report {
    negative: u64,
    estimate_fail: u64,
    symmetry_fail: u64,
    monotone_fail: u64,
    monotone_fail_small: u64,
}

fn scan(name: &str, f: &dyn Fn([i64; 4]) -> i64, limit: i64) -> Report {
    let mut report = Report {
        negative: 0,
        estimate_fail: 0,
        symmetry_fail: 0,
        monotone_fail: 0,
        monotone_fail_small: 0,
    };
    let mut x = [1_i64; 4];
    loop {
        for dir in 0..4 {
            let p = cost(f, x, dir);
            if p < 0 {
                report.negative += 1;
            }
            let mut y = x;
            y[dir] = y[dir].saturating_mul(2);
            let q = cost(f, y, dir);
            // If p <= 1/9, require q <= (29/50) p^2.
            if 9 * p <= 1 && 50 * q > 29 * p * p {
                report.estimate_fail += 1;
            }
            if q > p {
                report.monotone_fail += 1;
                if 9 * p <= 1 {
                    report.monotone_fail_small += 1;
                }
            }
        }
        for i in 0..4 {
            for j in (i + 1)..4 {
                if f(x) != f(transposed(x, i, j)) {
                    report.symmetry_fail += 1;
                }
            }
        }
        // Next box in 1..=limit, odometer on four coordinates.
        let mut k = 0;
        loop {
            if x[k] < limit {
                x[k] += 1;
                break;
            }
            x[k] = 1;
            k += 1;
            if k == 4 {
                println!(
                    "{name} grid=1..={limit} negative={} estimate_fail={} symmetry_fail={} monotone_fail={} monotone_fail_at_most_one_ninth={}",
                    report.negative,
                    report.estimate_fail,
                    report.symmetry_fail,
                    report.monotone_fail,
                    report.monotone_fail_small
                );
                return report;
            }
        }
    }
}

fn witness(t: i64, c: i64) -> bool {
    let u0 = t / 2;
    let u = [u0, 1, 1, 1];
    let p = cost(&|x| plateau(t, c, x), u, 0);
    let mut du = u;
    du[0] *= 2;
    let q = cost(&|x| plateau(t, c, x), du, 0);
    let doubled_side = 4 * u0;
    println!("witness t={t} c={c} u0={u0} cost_u={p} cost_du={q} four_u0={doubled_side}");
    p == c && q == 2 * c && q > p && doubled_side > t && 2 * u0 <= t
}

fn main() {
    let mut failed = false;
    for t in 2..=100 {
        let u0 = t / 2;
        if 2 * u0 > t || 4 * u0 <= t || u0 < 1 {
            println!("floor witness arithmetic failed at t={t}");
            failed = true;
        }
    }
    for (t, c) in [(2, 10), (3, 7), (4, 2)] {
        if !witness(t, c) {
            println!("witness values failed at t={t} c={c}");
            failed = true;
        }
        let report = scan(&format!("plateau t={t} c={c}"), &|x| plateau(t, c, x), 32);
        if report.negative != 0
            || report.estimate_fail != 0
            || report.symmetry_fail != 0
            || report.monotone_fail == 0
            || report.monotone_fail_small != 0
        {
            println!("plateau checks failed at t={t} c={c}");
            failed = true;
        }
    }
    let z = scan("control zero", &zero, 8);
    let k = scan("control constant", &constant, 8);
    if z.negative != 0
        || z.estimate_fail != 0
        || z.symmetry_fail != 0
        || z.monotone_fail != 0
        || k.negative != 0
        || k.estimate_fail != 0
        || k.symmetry_fail != 0
        || k.monotone_fail != 0
    {
        println!("control checks failed");
        failed = true;
    }
    if failed {
        println!("A CHECK FAILED");
        std::process::exit(1);
    }
    println!("ALL CHECKS PASSED");
}
