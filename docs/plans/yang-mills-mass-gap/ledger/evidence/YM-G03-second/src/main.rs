mod alg;
mod engine;
mod field;
mod o3;
mod poly;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let want = |name: &str| args.len() < 2 || args.iter().any(|a| a == name || a == "all");
    let t0 = std::time::Instant::now();
    if want("o3") {
        let ok = o3::run();
        println!("[time {:.1}s]\n", t0.elapsed().as_secs_f64());
        if !ok {
            println!("O(3) acceptance failed: no gauge result is reported.");
            std::process::exit(1);
        }
    }
}
