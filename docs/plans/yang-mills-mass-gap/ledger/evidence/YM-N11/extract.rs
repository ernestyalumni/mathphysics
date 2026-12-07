// Extract complete zero-momentum plaquette bins, independently of the archived fitter.
use std::collections::BTreeSet;
use std::env;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

fn main() {
    let args: Vec<String> = env::args().collect();
    assert!(args.len() >= 3, "extract OUT INPUTS...");
    let mut out = BufWriter::new(File::create(&args[1]).unwrap());
    for input in &args[2..] {
        let name = Path::new(input).file_name().unwrap().to_str().unwrap();
        let mut expected = BTreeSet::new();
        let mut seen = BTreeSet::new();
        let mut index = 0usize;
        let mut g0 = Vec::<String>::new();
        let mut count = None;
        let mut seed = None::<u32>;
        let mut beta = None::<String>;
        let mut block = 0usize;
        let mut buf = String::new();
        let mut reader = BufReader::with_capacity(256 * 1024, File::open(input).unwrap());
        let mut trailing_bytes = false;
        loop {
            buf.clear();
            if reader.read_line(&mut buf).unwrap() == 0 {
                break;
            }
            if !buf.ends_with('\n') {
                trailing_bytes = true;
                break;
            }
            let line = buf.trim_end();
            if let Some(header) = line.strip_prefix("# dispersion_scan ") {
                let get = |k: &str| {
                    header
                        .split_whitespace()
                        .find_map(|s| s.strip_prefix(k))
                        .unwrap()
                };
                assert_eq!(
                    (get("L="), get("T="), get("tmax="), get("levels=")),
                    ("24", "16", "8", "0,4,8,16")
                );
                seed = Some(get("seed=").parse().unwrap());
                beta = Some(get("beta=").to_owned());
                block = get("bin=").parse().unwrap();
                continue;
            }
            if let Some(header) = line.strip_prefix("# ") {
                let a: Vec<_> = header.split_whitespace().collect();
                if matches!(a.first(), Some(&"G") | Some(&"P")) {
                    if a[0] == "G" && a[1] == "0" {
                        assert_eq!(&a[2..], ["0", "0", "0", "1"]);
                    }
                    assert!(expected.insert((a[0].as_bytes()[0], a[1].parse::<usize>().unwrap())));
                }
                continue;
            }
            let mut columns = line.splitn(5, '\t');
            let kind = columns.next().unwrap();
            let i: usize = columns.next().unwrap().parse().unwrap();
            let class: usize = columns.next().unwrap().parse().unwrap();
            let n: usize = columns.next().unwrap().parse().unwrap();
            let values = columns.next().unwrap();
            assert_eq!(i, index);
            assert_eq!(n, block);
            assert_eq!(count.get_or_insert(n), &n);
            if kind == "GB" {
                assert_eq!(class, 0);
                assert_eq!(seen, expected);
                assert_eq!(g0.len(), 90);
                assert_eq!(values.split('\t').count(), 4);
                writeln!(
                    out,
                    "{}\t{}\t{index}\t{n}\t{}",
                    beta.as_ref().unwrap(),
                    seed.unwrap(),
                    g0.join("\t")
                )
                .unwrap();
                seen.clear();
                g0.clear();
                count = None;
                index += 1;
            } else {
                assert!(kind == "G" || kind == "P");
                assert!(seen.insert((kind.as_bytes()[0], class)));
                if kind == "G" && class == 0 {
                    g0 = values
                        .split('\t')
                        .map(|s| {
                            assert!(s.parse::<f64>().unwrap().is_finite());
                            s.to_owned()
                        })
                        .collect();
                }
            }
        }
        assert!(index >= 2 && seed.is_some() && beta.is_some());
        println!(
            "{name} complete_bins={index} dropped_trailing_block={}",
            !seen.is_empty() || trailing_bytes
        );
    }
}
