// Standalone, offline reducer for the nine-node YM-N09d matched replay.
// Manifest rows: node_index replica_index registered_seed fine.tsv original.tsv
// The two paths may be absolute or relative to the manifest directory.
use std::array;
use std::collections::BTreeMap;
use std::env;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Lines};
use std::path::Path;

const A: f64 = 0.125233408511;
const X: [f64; 9] = [
    -A, -0.09375, -0.0625, -0.03125, 0.0, 0.03125, 0.0625, 0.09375, A,
];
const BETA: f64 = 2.3467;
const MEAS: usize = 150_000;
const BATCH: usize = 6_000;
const NB: usize = MEAS / BATCH;
const TOL: f64 = 3e-9;
type Result<T> = std::result::Result<T, String>;
type Rows = Lines<BufReader<File>>;

#[derive(Clone, Copy, Default)]
struct Stats {
    plus: f64,
    minus: f64,
    plus2: f64,
    minus2: f64,
    plain: f64,
    integrated: f64,
}
impl Stats {
    fn add(&mut self, s: Self, w: f64) {
        self.plus += w * s.plus;
        self.minus += w * s.minus;
        self.plus2 += w * s.plus2;
        self.minus2 += w * s.minus2;
        self.plain += w * s.plain;
        self.integrated += w * s.integrated;
    }
    fn observe(&mut self, p: f64, q: f64, left: f64, right: f64) {
        let (a, b) = ((right * p).exp(), (left * p).exp());
        self.add(
            Self {
                plus: a,
                minus: b,
                plus2: a * a,
                minus2: b * b,
                plain: p,
                integrated: q,
            },
            1.,
        );
    }
}
#[derive(Clone, Copy)]
struct Chain {
    all: Stats,
    batches: [Stats; NB],
    max_difference: f64,
}
fn geometry(i: usize) -> (f64, f64, f64) {
    let z = X[i];
    let left = if i == 0 { 0. } else { (X[i - 1] - z) / 2. };
    let right = if i + 1 == X.len() {
        0.
    } else {
        (X[i + 1] - z) / 2.
    };
    (BETA * left, BETA * right, right - left)
}
fn line(it: &mut Rows) -> Result<String> {
    it.next()
        .ok_or("unexpected end of stream")?
        .map_err(|e| e.to_string())
}
fn has_field<'a>(header: &'a str, field: &str) -> Result<&'a str> {
    header
        .split_whitespace()
        .filter_map(|item| item.split_once('='))
        .find(|(k, _)| *k == field)
        .map(|(_, v)| v)
        .ok_or_else(|| format!("missing {field}"))
}
fn open(path: &Path, i: usize, r: usize, seed: u64, block: usize) -> Result<Rows> {
    let mut rows =
        BufReader::new(File::open(path).map_err(|e| format!("{}: {e}", path.display()))?).lines();
    let h = line(&mut rows)?;
    if !h.starts_with("# twist_node sides=[12, 12, 12, 6] ") {
        return Err(format!("wrong geometry: {h}"));
    }
    let z = has_field(&h, "z")?
        .parse::<f64>()
        .map_err(|e| e.to_string())?;
    if !z.is_finite() || (z - X[i]).abs() > 5e-13 {
        return Err(format!("wrong twist: {z}"));
    }
    for (key, want) in [
        ("beta", BETA.to_string()),
        ("axes", "0".into()),
        ("seed", seed.to_string()),
        ("replica", r.to_string()),
        ("burn", "3000".into()),
        ("meas", MEAS.to_string()),
        ("overrelax", "1".into()),
        ("stack", "144".into()),
        ("block", block.to_string()),
    ] {
        if has_field(&h, key)? != want {
            return Err(format!("wrong {key} in {h}"));
        }
    }
    if line(&mut rows)? != "block\tplain\tintegrated" {
        return Err("wrong measurement columns".into());
    }
    Ok(rows)
}
fn observation(rows: &mut Rows, row: usize) -> Result<(f64, f64)> {
    let s = line(rows)?;
    let mut f = s.split_whitespace();
    let idx = f.next().and_then(|v| v.parse::<usize>().ok());
    let mut next = || {
        f.next()
            .and_then(|v| v.parse::<f64>().ok())
            .filter(|v| v.is_finite() && v.abs() <= 144.00000001)
    };
    let (p, q) = (next(), next());
    match (idx, p, q, f.next()) {
        (Some(n), Some(p), Some(q), None) if n == row => Ok((p, q)),
        _ => Err(format!("unexpected row {row}: {s}")),
    }
}
fn finish(rows: &mut Rows) -> Result<f64> {
    let marker = line(rows)?;
    if !marker.starts_with("# done seconds=") || rows.next().is_some() {
        return Err("missing or misplaced completion marker".into());
    }
    let seconds = has_field(&marker, "seconds")?
        .parse::<f64>()
        .map_err(|e| e.to_string())?;
    let end = has_field(&marker, "plaquette")?
        .parse::<f64>()
        .map_err(|e| e.to_string())?;
    if !seconds.is_finite() || seconds < 0. || !end.is_finite() || end.abs() > 1. {
        return Err("invalid completion data".into());
    }
    Ok(end)
}
fn read_chain(fine: &Path, old: &Path, i: usize, r: usize, seed: u64) -> Result<Chain> {
    let (mut f, mut o) = (open(fine, i, r, seed, 1)?, open(old, i, r, seed, 100)?);
    let (left, right, _) = geometry(i);
    let mut c = Chain {
        all: Stats::default(),
        batches: [Stats::default(); NB],
        max_difference: 0.,
    };
    for k in 0..MEAS / 100 {
        let (mut p, mut q) = (0., 0.);
        for j in k * 100..(k + 1) * 100 {
            let (v, w) = observation(&mut f, j)?;
            p += v;
            q += w;
            c.batches[j / BATCH].observe(v, w, left, right);
        }
        let (v, w) = observation(&mut o, k)?;
        let delta = (p / 100. - v).abs().max((q / 100. - w).abs());
        if delta > TOL {
            return Err(format!(
                "unmatched reaggregation at node {i}, replica {r}, block {k}, difference {delta}"
            ));
        }
        c.max_difference = c.max_difference.max(delta);
    }
    if finish(&mut f)? != finish(&mut o)? {
        return Err(format!(
            "final printed plaquette differs at node {i}, replica {r}"
        ));
    }
    for b in &c.batches {
        c.all.add(*b, 1.)
    }
    Ok(c)
}
type Data = BTreeMap<(usize, usize), Chain>;
fn estimate(
    d: &Data,
    rep: Option<usize>,
    omit: Option<(usize, usize, usize)>,
) -> ([f64; 7], (f64, usize, &'static str)) {
    let (mut l, mut trap, mut integrated) = (0., 0., 0.);
    let (mut rect_plain, mut rect_integrated) = (0., 0.);
    let mut least = (f64::INFINITY, 0, "");
    for i in 0..X.len() {
        let mut s = Stats::default();
        let mut n = 0;
        for r in 0..4 {
            if rep == Some(r) {
                continue;
            }
            let c = &d[&(i, r)];
            let mut a = c.all;
            let mut rows = MEAS;
            if let Some((ni, nr, k)) = omit {
                if (ni, nr) == (i, r) {
                    a.add(c.batches[k], -1.);
                    rows -= BATCH;
                }
            }
            s.add(a, 1. / rows as f64);
            n += 1;
        }
        let factor = 1. / n as f64;
        l += s.minus.ln() - s.plus.ln();
        if i == 0 || i == X.len() - 1 {
            rect_plain -= BETA * A * factor * s.plain;
            rect_integrated -= BETA * A * factor * s.integrated;
        }
        let w = geometry(i).2;
        trap -= BETA * w * factor * s.plain;
        integrated -= BETA * w * factor * s.integrated;
        for (m, m2, name) in [(s.plus, s.plus2, "right"), (s.minus, s.minus2, "left")] {
            let e = m * m * factor / m2;
            if e < least.0 {
                least = (e, i, name)
            }
        }
    }
    (
        [
            l,
            l - trap,
            l - integrated,
            rect_plain,
            rect_integrated,
            l - rect_plain,
            l - rect_integrated,
        ],
        least,
    )
}
fn jack_variance(values: &[[f64; 7]]) -> [f64; 7] {
    let n = values.len() as f64;
    array::from_fn(|k| {
        let mean = values.iter().map(|x| x[k]).sum::<f64>() / n;
        (n - 1.) / n * values.iter().map(|x| (x[k] - mean).powi(2)).sum::<f64>()
    })
}
fn run(file: &Path, endpoints: bool) -> Result<()> {
    let parent = file.parent().unwrap_or(Path::new("."));
    let mut d = Data::new();
    for row in std::fs::read_to_string(file)
        .map_err(|e| e.to_string())?
        .lines()
    {
        let s = row.trim();
        if s.starts_with('#') || s.is_empty() {
            continue;
        }
        let [i, r, seed, f, o]: [&str; 5] = s
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "expected node replica seed fine.tsv original.tsv")?;
        let (i, r, seed) = (
            i.parse::<usize>().map_err(|e| e.to_string())?,
            r.parse::<usize>().map_err(|e| e.to_string())?,
            seed.parse::<u64>().map_err(|e| e.to_string())?,
        );
        if i >= 9 || r >= 4 || seed != 156_020_000 + (100 * i + r) as u64 || d.contains_key(&(i, r))
        {
            return Err("invalid/repeated node, replica or seed".into());
        }
        d.insert(
            (i, r),
            read_chain(&parent.join(f), &parent.join(o), i, r, seed)?,
        );
    }
    if d.len() != 36 {
        return Err(format!("only {} of 36 matched chains", d.len()));
    }
    let (value, ess) = estimate(&d, None, None);
    let group: Vec<_> = (0..4).map(|r| estimate(&d, Some(r), None).0).collect();
    let v = jack_variance(&group);
    let mut vb = [0.; 7];
    for &(i, r) in d.keys() {
        let b: Vec<_> = (0..NB)
            .map(|k| estimate(&d, None, Some((i, r, k))).0)
            .collect();
        for (a, j) in vb.iter_mut().zip(jack_variance(&b)) {
            *a += j
        }
    }
    println!(
        "matched 36/36; max reaggregation error {:.3e}",
        d.values().map(|c| c.max_difference).fold(0., f64::max)
    );
    println!("quantity\testimate\treplica_group_SE\tbatch_SE");
    for (k, label) in [
        "inner_log_ratio",
        "minus_plain_trapezoid",
        "minus_integrated_trapezoid",
        "endpoint_rectangle_plain",
        "endpoint_rectangle_integrated",
        "minus_endpoint_rectangle_plain",
        "minus_endpoint_rectangle_integrated",
    ]
    .iter()
    .take(if endpoints { 7 } else { 3 })
    .enumerate()
    {
        println!(
            "{label}\t{:.10}\t{:.10}\t{:.10}",
            value[k],
            v[k].sqrt(),
            vb[k].sqrt()
        )
    }
    println!(
        "minimum weight ESS fraction {:.7} at node {} ({:.12}), {} tilt",
        ess.0, ess.1, X[ess.1], ess.2
    );
    Ok(())
}
fn check() -> Result<()> {
    // The factor 16 makes every tilted state mass an integer on this control grid.
    let mut num = 1i128;
    let mut den = 1i128;
    let mut log_ratio = 0.;
    for (x, left, right) in [(-2, -2, -1), (0, -1, 1), (2, 1, 2)] {
        let mut control = Stats::default();
        let (mut a, mut b) = (0i128, 0i128);
        for (v, w) in [(-1, 3), (0, 2), (2, 1)] {
            let mass = |k: i32| -> i128 { w * (1i128 << (4 + k * v) as u32) };
            a += mass(right);
            b += mass(left);
            let mut y = Stats::default();
            y.observe(
                v as f64,
                0.,
                (left - x) as f64 * 2f64.ln(),
                (right - x) as f64 * 2f64.ln(),
            );
            control.add(y, mass(x) as f64);
        }
        num *= b;
        den *= a;
        log_ratio += control.minus.ln() - control.plus.ln();
    }
    if 4 * num != 3 * den || (log_ratio - (0.75f64).ln()).abs() > 1e-13 {
        return Err("finite control failed".into());
    }
    println!("exact three-state endpoint ratio 3/4; floating log ratio {log_ratio:.12}");
    Ok(())
}
fn main() -> io::Result<()> {
    let arg = env::args().nth(1).unwrap_or_default();
    let result = if arg == "--check" {
        check()
    } else if arg.is_empty() {
        Err("usage: reduce --check | MANIFEST".into())
    } else {
        if arg == "--endpoint" {
            env::args()
                .nth(2)
                .ok_or("expected replay manifest".into())
                .and_then(|f| run(Path::new(&f), true))
        } else {
            run(Path::new(&arg), false)
        }
    };
    result.map_err(io::Error::other)
}
