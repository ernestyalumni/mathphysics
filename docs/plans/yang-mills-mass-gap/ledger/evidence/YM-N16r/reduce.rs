// Independent scalar reduction of the one-layer chains. No crate dependencies.
use std::collections::BTreeSet;
use std::{env, fs, path::Path};

const SIZES: [usize; 3] = [8, 12, 16];
const GRID: usize = 25;
const BLOCK: usize = 1_000;
const BLOCKS: usize = 20;
const N: usize = BLOCK * BLOCKS;
type Five = [f64; 5];

fn beta(k: usize) -> f64 {
    (600 + 25 * k) as f64 / 1000.0
}

fn name(l: usize, k: usize) -> String {
    format!("L{l:02}_b{:04}.txt", 600 + 25 * k)
}

struct Chain {
    sums: [Five; BLOCKS], // |M|, M^2, M^4, spatial, temporal
    acceptance: f64,
}

fn read_chain(dir: &Path, l: usize, k: usize) -> Result<Chain, String> {
    let contents = fs::read_to_string(dir.join(name(l, k))).map_err(|e| e.to_string())?;
    let mut lines = contents.lines();
    let h: Vec<_> = lines.next().unwrap_or("").split_whitespace().collect();
    let seed = 0x4e16_0000_0000u64 + (1000 * l + k) as u64;
    if h.len() != 15
        || h[..2] != ["#", "L"]
        || h[2] != l.to_string()
        || h[3] != "beta"
        || h[4].parse::<f64>() != Ok(beta(k))
        || h[5] != "seed"
        || h[6].parse::<u64>() != Ok(seed)
        || h[7] != "eps"
        || h[9..] != ["hits", "3", "therm", "2000", "meas", "20000"]
    {
        return Err("header disagrees with the registered run".into());
    }
    // The program rounds epsilon to six decimal places in the header.
    let eps: f64 = h[8].parse().map_err(|_| "invalid eps")?;
    if !(eps > 0.0 && eps <= std::f64::consts::PI + 0.5e-6) {
        return Err("eps outside proposal support".into());
    }
    let mut sums = [[0.0; 5]; BLOCKS];
    for row in 0..N {
        let line = lines
            .next()
            .ok_or_else(|| format!("missing row {}", row + 1))?;
        let mut fields = line.split_whitespace();
        let mut values = [0.0; 3];
        for value in &mut values {
            *value = fields
                .next()
                .and_then(|s| s.parse::<f64>().ok())
                .filter(|x| (-1.0..=1.0).contains(x))
                .ok_or_else(|| format!("invalid measurement at row {}", row + 1))?;
        }
        if fields.next().is_some() {
            return Err(format!("extra column at row {}", row + 1));
        }
        let [m, s, t] = values;
        let m2 = m * m;
        for (sum, val) in sums[row / BLOCK]
            .iter_mut()
            .zip([m.abs(), m2, m2 * m2, s, t])
        {
            *sum += val;
        }
    }
    let footer: Vec<_> = lines.next().unwrap_or("").split_whitespace().collect();
    if footer.len() != 3 || footer[..2] != ["#", "acceptance"] || lines.next().is_some() {
        return Err("expected exactly 20000 rows followed by one acceptance footer".into());
    }
    let acceptance = footer[2]
        .parse()
        .ok()
        .filter(|x| (0.0..=1.0).contains(x))
        .ok_or("invalid acceptance")?;
    Ok(Chain { sums, acceptance })
}

fn grid(dir: &Path) -> Result<Vec<Vec<Chain>>, String> {
    let expected: BTreeSet<_> = SIZES
        .iter()
        .flat_map(|&l| (0..GRID).map(move |k| name(l, k)))
        .collect();
    let mut problems = Vec::new();
    for entry in fs::read_dir(dir).map_err(|e| e.to_string())? {
        let e = entry.map_err(|e| e.to_string())?;
        let file = e.file_name().to_string_lossy().into_owned();
        let kind = e.file_type().map_err(|e| e.to_string())?;
        if expected.contains(&file) && !kind.is_file() {
            problems.push(format!("{file}: expected a regular file"));
        } else if !kind.is_dir() && !expected.contains(&file) {
            problems.push(format!("{file}: unexpected file"));
        }
    }
    let mut result = Vec::new();
    for l in SIZES {
        let mut chains = Vec::new();
        for k in 0..GRID {
            match read_chain(dir, l, k) {
                Ok(chain) => chains.push(chain),
                Err(e) => problems.push(format!("{}: {e}", name(l, k))),
            }
        }
        result.push(chains);
    }
    if problems.is_empty() {
        Ok(result)
    } else {
        Err(problems.join("\n"))
    }
}

fn observables(chain: &Chain, l: usize, omit: Option<usize>) -> Five {
    let mut moments = [0.0; 5];
    for (i, block) in chain.sums.iter().enumerate() {
        if Some(i) != omit {
            for (sum, x) in moments.iter_mut().zip(block) {
                *sum += x;
            }
        }
    }
    let rows = N - if omit.is_some() { BLOCK } else { 0 };
    let [abs, m2, m4, spatial, temporal] = moments.map(|x| x / rows as f64);
    [
        abs,
        1.0 - m4 / (3.0 * m2 * m2),
        l.pow(3) as f64 * (m2 - abs * abs),
        spatial,
        temporal,
    ]
}

fn jackknife(x: &[f64]) -> f64 {
    let n = x.len() as f64;
    let mean = x.iter().sum::<f64>() / n;
    ((n - 1.0) / n * x.iter().map(|v| (v - mean).powi(2)).sum::<f64>()).sqrt()
}

struct Crossing {
    peak: usize,
    candidates: Vec<(usize, f64)>,
    selected: (usize, f64),
}

fn crossing(smaller: &[Five], larger: &[Five]) -> Result<Crossing, String> {
    let mut peak = 0;
    for k in 1..GRID {
        if larger[k][2] > larger[peak][2] {
            peak = k;
        }
    }
    let mut candidates = Vec::new();
    for k in 0..GRID - 1 {
        let d0 = larger[k][1] - smaller[k][1];
        let d1 = larger[k + 1][1] - smaller[k + 1][1];
        if d0 < 0.0 && d1 > 0.0 {
            let root = beta(k) - (beta(k + 1) - beta(k)) * d0 / (d1 - d0);
            candidates.push((k, root));
        }
    }
    let selected = *candidates
        .iter()
        .min_by(|a, b| {
            (a.1 - beta(peak))
                .abs()
                .total_cmp(&(b.1 - beta(peak)).abs())
        })
        .ok_or("no negative-to-positive crossing")?;
    Ok(Crossing {
        peak,
        candidates,
        selected,
    })
}

// I_n(x) = sum_j (x/2)^(2j+n) / (j! (j+n)!).
fn bessel_i(n: usize, x: f64) -> f64 {
    let mut term = (x / 2.0).powi(n as i32) / (1..=n).product::<usize>() as f64;
    let mut sum = term;
    for j in 1.. {
        term *= (x * x / 4.0) / (j * (j + n)) as f64;
        let next = sum + term;
        if next == sum {
            break;
        }
        sum = next;
    }
    sum
}

fn reduce(chains: &[Vec<Chain>]) -> Result<(), String> {
    // Each slice contains the entire grid after the same block deletion.
    // Slice BLOCKS is the full sample.
    let samples: Vec<Vec<Vec<Five>>> = (0..=BLOCKS)
        .map(|j| {
            let omit = (j < BLOCKS).then_some(j);
            chains
                .iter()
                .zip(SIZES)
                .map(|(row, l)| row.iter().map(|c| observables(c, l, omit)).collect())
                .collect()
        })
        .collect();
    let full = &samples[BLOCKS];
    println!(
        "validation PASS chains=75 rows_per_chain={N} rows_total={} failed_files=0",
        75 * N
    );
    println!("# chain L beta acceptance absM se_absM U4 se_U4 chi se_chi spatial se_spatial temporal se_temporal");
    for (i, &l) in SIZES.iter().enumerate() {
        for k in 0..GRID {
            print!("chain {l} {:.3} {:.6}", beta(k), chains[i][k].acceptance);
            for h in 0..5 {
                let replicates: Vec<_> = samples[..BLOCKS].iter().map(|s| s[i][k][h]).collect();
                print!(" {:.12} {:.12}", full[i][k][h], jackknife(&replicates));
            }
            println!();
        }
    }
    let mut c = true;
    for pair in 0..2 {
        let (l1, l2) = (SIZES[pair], SIZES[pair + 1]);
        let roots = crossing(&full[pair], &full[pair + 1])?;
        let peak = roots.peak;
        println!(
            "peak {l2} {:.3} {:.12}",
            beta(peak),
            full[pair + 1][peak][2]
        );
        for (k, root) in roots.candidates {
            println!(
                "candidate {l1} {l2} {:.3} {:.3} {root:.12}",
                beta(k),
                beta(k + 1)
            );
        }
        let mut replicates = Vec::new();
        for (j, grid) in samples[..BLOCKS].iter().enumerate() {
            let r = crossing(&grid[pair], &grid[pair + 1])?;
            println!(
                "replicate {l1} {l2} {} {:.3} {:.3} {:.12}",
                j + 1,
                beta(r.peak),
                beta(r.selected.0),
                r.selected.1
            );
            replicates.push(r.selected.1);
        }
        let root = roots.selected.1;
        c &= (0.70588..=1.01092).contains(&root);
        println!(
            "crossing {l1} {l2} {root:.12} {:.12}",
            jackknife(&replicates)
        );
    }
    let reference = bessel_i(2, 0.6) / bessel_i(1, 0.6);
    println!("reference {reference:.15}");
    let mut s1 = true;
    for (i, l) in SIZES.iter().enumerate() {
        let ds = full[i][0][3] - reference;
        let dt = full[i][0][4] - reference;
        s1 &= ds.abs().max(dt.abs()) <= 0.01;
        println!("s1_offsets {l} {ds:.12} {dt:.12}");
    }
    let s2 = full[2][0][1] < 0.2;
    let s3 = full[2][GRID - 1][1] > 0.6;
    for (label, ok) in [
        ("C", c),
        ("S1", s1),
        ("S2", s2),
        ("S3", s3),
        ("decision", c && s1 && s2 && s3),
    ] {
        println!("{label} {}", if ok { "PASS" } else { "FAIL" });
    }
    Ok(())
}

fn main() {
    let args: Vec<_> = env::args_os().collect();
    if args.len() != 2 {
        eprintln!("usage: reduce RAW_DIRECTORY");
        std::process::exit(2);
    }
    if let Err(e) = grid(Path::new(&args[1])).and_then(|chains| reduce(&chains)) {
        eprintln!("{e}");
        std::process::exit(1);
    }
}
