mod alg;
mod chars;
mod compare;
mod corner;
mod engine;
mod field;
mod gauge;
mod hopf;
mod numerics;
mod o3;
mod poly;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let want = |name: &str| args.len() < 2 || args.iter().any(|a| a == name || a == "all");
    let t0 = std::time::Instant::now();
    let mut ok = true;
    let mut stamp = |label: &str| println!("[{} done at {:.1}s]\n", label, t0.elapsed().as_secs_f64());
    if want("o3") {
        let pass = o3::run();
        stamp("o3");
        if !pass {
            println!("O(3) acceptance failed: no gauge result is reported.");
            std::process::exit(1);
        }
    }
    if want("pointwise") {
        ok &= gauge::pointwise();
        stamp("pointwise");
    }
    if want("second") {
        ok &= gauge::second_order_exact(4);
        stamp("second");
    }
    if want("rule") {
        ok &= numerics::rule_check();
        stamp("rule");
    }
    if want("second-quad") {
        ok &= numerics::second_order_check();
        stamp("second-quad");
    }
    if want("finite-b") {
        ok &= numerics::second_order_finite_b();
        stamp("finite-b");
    }
    if want("chars") {
        ok &= chars::run();
        ok &= numerics::character_check();
        stamp("chars");
    }
    if want("corner") {
        ok &= corner::run();
        stamp("corner");
    }
    if want("fourth-real") {
        ok &= numerics::fourth_order_real_family();
        stamp("fourth-real");
    }
    if want("fourth") {
        ok &= numerics::fourth_order_haar();
        stamp("fourth");
    }
    if args.iter().any(|a| a == "compare") {
        compare::run();
        stamp("compare");
    }
    println!("ALL CHECKS: {}", if ok { "PASS" } else { "FAIL" });
    if !ok {
        std::process::exit(1);
    }
}
