//! YM-N27Sfix comparator, standard library only. Reads reducer outputs; touches no stream.
//!
//!   compare_tables energies <X> <Y> [--list]
//!       Each of X and Y is a producer table (`dispersion_fit kappa` output) or a second-reducer output (`CLASS` lines).
//!       For every record (channel, class, t*) in both: the selected time t' and the energy at t'. The producer table
//!       prints times 0..4 with 10 decimals; a record whose t' is above 4 has no producer value and is skipped when the
//!       producer is one of the two files (counted as `no printed value`). A record passes if
//!           |x - y| <= 1e-8 |y| + a,
//!       with a = 5.01e-11 when either file is a producer table (half a unit of its last printed decimal) and a = 0
//!       otherwise. Also reported: the count without the allowance and the largest relative difference.
//!   compare_tables numbers <X> <Y>
//!       Line-by-line numeric comparison of two outputs of the same format: the skeleton of each line (text with
//!       numbers replaced) must be equal; per leading word, the largest absolute difference of the numbers.
use std::collections::BTreeMap;
use std::fs;

#[derive(Clone, Debug)]
struct Rec {
    tprime: Option<usize>,
    energy: Option<f64>,
}

type Key = (String, usize, usize); // channel, class, t*

fn parse_producer(text: &str) -> Option<BTreeMap<Key, Rec>> {
    let mut tstars: Vec<usize> = Vec::new();
    let mut out = BTreeMap::new();
    for line in text.lines() {
        if let Some(rest) = line.split("t used at t* = ").nth(1) {
            tstars = rest.split(',').map(|x| x.trim().parse().unwrap()).collect();
            continue;
        }
        let parts: Vec<&str> = line.split('|').collect();
        if parts.len() != 3 || tstars.is_empty() {
            continue;
        }
        let head: Vec<&str> = parts[0].split_whitespace().collect();
        if head.len() < 4 || !["G", "P", "E"].contains(&head[0]) {
            continue;
        }
        let class: usize = head[1].parse().unwrap();
        let cols: Vec<Option<f64>> = parts[1]
            .split_whitespace()
            .map(|c| if c == "-" { None } else { Some(c.split('(').next().unwrap().parse().unwrap()) })
            .collect();
        let used: Vec<&str> = parts[2].split_whitespace().take(tstars.len()).collect();
        for (i, &ts) in tstars.iter().enumerate() {
            let tp: Option<usize> = if used[i] == "-" { None } else { Some(used[i].parse().unwrap()) };
            let energy = tp.and_then(|t| cols.get(t).copied().flatten());
            out.insert((head[0].to_string(), class, ts), Rec { tprime: tp, energy });
        }
    }
    if out.is_empty() { None } else { Some(out) }
}

fn parse_second(text: &str) -> Option<BTreeMap<Key, Rec>> {
    let mut out = BTreeMap::new();
    for line in text.lines() {
        let w: Vec<&str> = line.split_whitespace().collect();
        if w.len() == 7 && w[0] == "CLASS" {
            let ts: usize = w[1].parse().unwrap();
            let class: usize = w[3].parse().unwrap();
            let tp: Option<usize> = if w[4] == "-" { None } else { Some(w[4].parse().unwrap()) };
            let energy = tp.map(|_| w[5].parse::<f64>().unwrap());
            out.insert((w[2].to_string(), class, ts), Rec { tprime: tp, energy });
        }
    }
    if out.is_empty() { None } else { Some(out) }
}

fn load(path: &str) -> (BTreeMap<Key, Rec>, bool) {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    if let Some(m) = parse_second(&text) {
        return (m, false);
    }
    (parse_producer(&text).unwrap_or_else(|| panic!("{path}: neither a producer table nor second-reducer output")), true)
}

fn energies(x: &str, y: &str, list: bool) {
    let ((a, a_prod), (b, b_prod)) = (load(x), load(y));
    let allow = if a_prod || b_prod { 5.01e-11 } else { 0.0 };
    let (mut compared, mut same_t, mut diff_t, mut fail, mut fail_strict, mut skipped) = (0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
    let (mut unmatched, mut no_value) = (0usize, 0usize);
    let mut per_channel: BTreeMap<String, usize> = BTreeMap::new();
    let mut max_rel = 0.0f64;
    let mut max_rel_at = String::new();
    let mut lines = Vec::new();
    for (key, ra) in &a {
        let Some(rb) = b.get(key) else {
            unmatched += 1;
            continue;
        };
        if ra.tprime == rb.tprime {
            same_t += 1;
        } else {
            diff_t += 1;
            lines.push(format!("TIME-DIFFERS {} {} t*={} t'={:?} against {:?}", key.0, key.1, key.2, ra.tprime, rb.tprime));
            continue;
        }
        let (Some(ex), Some(ey)) = (ra.energy, rb.energy) else {
            if ra.tprime.is_some() {
                no_value += 1;
            } else {
                skipped += 1;
            }
            continue;
        };
        compared += 1;
        let d = (ex - ey).abs();
        let rel = d / ey.abs();
        if rel > max_rel {
            max_rel = rel;
            max_rel_at = format!("{} {} t*={} t'={:?}", key.0, key.1, key.2, ra.tprime);
        }
        if d > 1e-8 * ey.abs() {
            fail_strict += 1;
        }
        if d > 1e-8 * ey.abs() + allow {
            fail += 1;
            *per_channel.entry(format!("{} {}", key.0, if key.1 == 0 { "class 0" } else { "other classes" })).or_insert(0) += 1;
            lines.push(format!("FAIL {} {} t*={} t'={} x={:.16} y={:.16} rel={:.3e}", key.0, key.1, key.2, ra.tprime.unwrap(), ex, ey, rel));
        }
    }
    println!("energies X={} ({}) Y={} ({}) allowance {allow:e}", x.rsplit('/').next().unwrap(), if a_prod { "producer" } else { "second" },
        y.rsplit('/').next().unwrap(), if b_prod { "producer" } else { "second" });
    println!("  records in X {}; in both with a value {compared}; same t' {same_t}; different t' {diff_t}; X-only {unmatched}; no printed value {no_value}; both without energy {skipped}", a.len());
    println!("  outside |x-y| <= 1e-8 |y| + a: {fail} (without the allowance: {fail_strict}); by channel {per_channel:?}");
    println!("  largest relative difference {max_rel:.3e} at {max_rel_at}");
    if list {
        for l in &lines {
            println!("  {l}");
        }
    } else {
        for l in lines.iter().filter(|l| l.starts_with("TIME")) {
            println!("  {l}");
        }
    }
}

/// Replace every number of a line by `#` and return the skeleton and the numbers.
fn skeleton(line: &str) -> (String, Vec<f64>) {
    let b: Vec<char> = line.chars().collect();
    let (mut s, mut nums) = (String::new(), Vec::new());
    let mut i = 0;
    while i < b.len() {
        let starts = b[i].is_ascii_digit()
            || ((b[i] == '-' || b[i] == '+') && i + 1 < b.len() && b[i + 1].is_ascii_digit() && (i == 0 || !b[i - 1].is_alphanumeric()));
        if starts && (i == 0 || !(b[i - 1].is_alphabetic() || b[i - 1] == '_')) {
            let mut j = i + 1;
            while j < b.len() && (b[j].is_ascii_digit() || b[j] == '.') {
                j += 1;
            }
            if j < b.len() && (b[j] == 'e' || b[j] == 'E') {
                let mut k = j + 1;
                if k < b.len() && (b[k] == '-' || b[k] == '+') {
                    k += 1;
                }
                if k < b.len() && b[k].is_ascii_digit() {
                    while k < b.len() && b[k].is_ascii_digit() {
                        k += 1;
                    }
                    j = k;
                }
            }
            let t: String = b[i..j].iter().collect();
            if let Ok(v) = t.parse::<f64>() {
                nums.push(v);
                s.push('#');
                i = j;
                continue;
            }
        }
        s.push(b[i]);
        i += 1;
    }
    (s, nums)
}

fn numbers(x: &str, y: &str) {
    let (tx, ty) = (fs::read_to_string(x).unwrap(), fs::read_to_string(y).unwrap());
    let (lx, ly): (Vec<&str>, Vec<&str>) = (tx.lines().collect(), ty.lines().collect());
    println!("numbers X={} Y={}: {} and {} lines", x.rsplit('/').next().unwrap(), y.rsplit('/').next().unwrap(), lx.len(), ly.len());
    let mut by_word: BTreeMap<String, (usize, usize, f64, usize)> = BTreeMap::new(); // lines, differing lines, max abs, line of max
    let mut structure = 0;
    for (n, (a, b)) in lx.iter().zip(ly.iter()).enumerate() {
        let (sa, na) = skeleton(a);
        let (sb, nb) = skeleton(b);
        if sa != sb || na.len() != nb.len() {
            structure += 1;
            println!("  STRUCTURE line {}: {:?} against {:?}", n + 1, a.chars().take(110).collect::<String>(), b.chars().take(110).collect::<String>());
            continue;
        }
        let word = a.split_whitespace().next().unwrap_or("").to_string();
        let e = by_word.entry(word).or_insert((0, 0, 0.0, 0));
        e.0 += 1;
        let m = na.iter().zip(&nb).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max);
        if m > 0.0 {
            e.1 += 1;
        }
        if m > e.2 {
            e.2 = m;
            e.3 = n + 1;
        }
    }
    println!("  lines with a different skeleton (a label, verdict, or count differs): {structure}");
    for (w, (n, d, m, at)) in &by_word {
        println!("  {w:14} lines {n:6}  with some difference {d:6}  largest absolute difference {m:.3e} (line {at})");
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    match args.get(1).map(|s| s.as_str()) {
        Some("energies") if args.len() >= 4 => energies(&args[2], &args[3], args.get(4).map(|s| s == "--list").unwrap_or(false)),
        Some("numbers") if args.len() == 4 => numbers(&args[2], &args[3]),
        _ => {
            eprintln!("usage: compare_tables energies <X> <Y> [--list] | compare_tables numbers <X> <Y>");
            std::process::exit(2);
        }
    }
}
