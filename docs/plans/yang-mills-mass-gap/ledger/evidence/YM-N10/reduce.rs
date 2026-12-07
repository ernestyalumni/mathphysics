// Reduce the preregistered D6 small-twist data. Inputs are two directories of completed TSVs.
use std::{
    env,
    fs::File,
    io::{BufRead, BufReader},
    path::Path,
};

const BETA: f64 = 2.3898;
const Z: [f64; 8] = [-0.09, -0.06, -0.03, -0.01, 0.01, 0.03, 0.06, 0.09];
const CHUNK: usize = 10_500;
const STEPS: usize = 1_050_000;
type Sums = [f64; 6];

fn add(a: &mut Sums, b: Sums) {
    for (x, y) in a.iter_mut().zip(b) {
        *x += y;
    }
}
fn tilt(k: usize) -> (f64, f64) {
    let l = if k == 0 {
        0.0
    } else {
        BETA * 0.5 * (Z[k - 1] - Z[k])
    };
    let r = if k == 7 {
        0.0
    } else {
        BETA * 0.5 * (Z[k + 1] - Z[k])
    };
    (l, r)
}
fn row(p: f64, i: f64, tilt: (f64, f64)) -> Sums {
    let l = (tilt.0 * p).exp();
    let r = (tilt.1 * p).exp();
    [p, i, l, r, l * l, r * r]
}
fn read(path: &Path, k: usize, r: usize) -> Vec<Sums> {
    let mut lines = BufReader::with_capacity(256 * 1024, File::open(path).unwrap()).lines();
    let header = lines.next().unwrap().unwrap();
    assert!(
        header.starts_with("# twist_node sides=[12, 12, 12, 6] beta=2.3898 axes=0 "),
        "{path:?}: {header}"
    );
    let find = |key: &str| {
        header
            .split_ascii_whitespace()
            .find_map(|x| x.strip_prefix(key))
            .unwrap()
            .to_owned()
    };
    assert_eq!(find("z=").parse::<f64>().unwrap(), Z[k]);
    assert_eq!(
        find("seed=").parse::<usize>().unwrap(),
        2_071_207_000 + 100 * k + r
    );
    assert_eq!(find("replica=").parse::<usize>().unwrap(), r);
    assert!(header.ends_with("burn=3000 meas=1050000 overrelax=1 block=1 stack=144"));
    assert_eq!(lines.next().unwrap().unwrap(), "block\tplain\tintegrated");
    let mut chunks = Vec::with_capacity(STEPS / CHUNK);
    let mut buf = [0.0; 6];
    let t = tilt(k);
    for n in 0..STEPS {
        let line = lines.next().expect("truncated acquisition").unwrap();
        let mut fields = line.split('\t');
        assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), n);
        let p = fields.next().unwrap().parse::<f64>().unwrap();
        let i = fields.next().unwrap().parse::<f64>().unwrap();
        assert!(
            p.is_finite()
                && i.is_finite()
                && p.abs() <= 144.000001
                && i.abs() <= 144.000001
                && fields.next().is_none()
        );
        add(&mut buf, row(p, i, t));
        if (n + 1) % CHUNK == 0 {
            chunks.push(buf);
            buf = [0.0; 6];
        }
    }
    let footer = lines.next().unwrap().unwrap();
    assert!(footer.starts_with("# done seconds=") && footer.contains(" plaquette="));
    assert!(lines.next().is_none());
    chunks
}
#[derive(Clone, Copy, Default)]
struct Stratum {
    half: [Sums; 2],
    sizes: [usize; 2],
}
impl Stratum {
    fn mean(&self, d: usize) -> f64 {
        (self.half[0][d] + self.half[1][d]) / (self.sizes[0] + self.sizes[1]) as f64
    }
    fn half_mean(&self, d: usize, h: usize) -> f64 {
        self.half[h][d] / self.sizes[h] as f64
    }
}
fn stats(chains: &[Stratum]) -> Vec<(String, f64)> {
    let mut out = Vec::new();
    let mut mean = [[0.0; 6]; 8];
    for k in 0..8 {
        for d in 0..6 {
            mean[k][d] = (chains[2 * k].mean(d) + chains[2 * k + 1].mean(d)) / 2.0;
        }
    }
    for k in 4..8 {
        let j = 7 - k;
        let suffix = format!("z{:03}", (100.0 * Z[k]).round() as u32);
        let gi = mean[k][1] + mean[j][1];
        let gp = mean[k][0] + mean[j][0];
        out.push((format!("g_int_{suffix}"), gi));
        out.push((format!("g_plain_{suffix}"), gp));
        out.push((format!("int_minus_plain_{suffix}"), gi - gp));
    }
    let mut l = 0.0;
    let mut p = 0.0;
    let mut i = 0.0;
    let mut min_ess = 1.0_f64;
    for k in 0..8 {
        l += mean[k][2].ln() - mean[k][3].ln();
        min_ess = min_ess
            .min(mean[k][2] * mean[k][2] / mean[k][4])
            .min(mean[k][3] * mean[k][3] / mean[k][5]);
        if k > 0 {
            let h = 0.5 * (Z[k] - Z[k - 1]) * BETA;
            p -= h * (mean[k][0] + mean[k - 1][0]);
            i -= h * (mean[k][1] + mean[k - 1][1]);
        }
    }
    for (key, value) in [
        ("L", l),
        ("P", p),
        ("I", i),
        ("L_minus_P", l - p),
        ("L_minus_I", l - i),
        ("minimum_ess_fraction", min_ess),
    ] {
        out.push((key.to_owned(), value));
    }
    for k in 0..8 {
        let h = &chains[2 * k];
        let c = &chains[2 * k + 1];
        out.push((format!("hot_minus_cold_k{k}"), h.mean(1) - c.mean(1)));
        out.push((
            format!("second_minus_first_k{k}"),
            (h.half_mean(1, 1) + c.half_mean(1, 1) - h.half_mean(1, 0) - c.half_mean(1, 0)) / 2.0,
        ));
        out.push((format!("ess_left_k{k}"), mean[k][2].powi(2) / mean[k][4]));
        out.push((format!("ess_right_k{k}"), mean[k][3].powi(2) / mean[k][5]));
    }
    out
}
fn jackknife(chunks: &[Vec<Sums>], chunk_size: usize) -> Vec<(String, f64, f64)> {
    let mut strata = vec![Stratum::default(); chunks.len()];
    for (s, cs) in strata.iter_mut().zip(chunks) {
        assert_eq!(cs.len() % 2, 0);
        for (j, b) in cs.iter().enumerate() {
            let h = usize::from(j >= cs.len() / 2);
            add(&mut s.half[h], *b);
            s.sizes[h] += chunk_size;
        }
    }
    let base = stats(&strata);
    let mut variance = vec![0.0; base.len()];
    for (r, cs) in chunks.iter().enumerate() {
        let full = strata[r];
        let mut deltas = Vec::with_capacity(cs.len());
        for (j, b) in cs.iter().enumerate() {
            let h = usize::from(j >= cs.len() / 2);
            strata[r].sizes[h] -= chunk_size;
            for (x, y) in strata[r].half[h].iter_mut().zip(b) {
                *x -= y;
            }
            deltas.push(
                stats(&strata)
                    .iter()
                    .zip(&base)
                    .map(|(a, b)| a.1 - b.1)
                    .collect::<Vec<_>>(),
            );
            strata[r] = full;
        }
        let n = cs.len() as f64;
        for (j, v) in variance.iter_mut().enumerate() {
            let avg = deltas.iter().map(|d| d[j]).sum::<f64>() / n;
            *v += (n - 1.0) / n * deltas.iter().map(|d| (d[j] - avg).powi(2)).sum::<f64>();
        }
    }
    base.into_iter()
        .zip(variance)
        .map(|((key, v), var)| (key, v, var.sqrt()))
        .collect()
}
fn control() {
    let zfun = |x: f64| 2.0 * (BETA * x).exp() + (-BETA * x).exp();
    let mut cs = Vec::new();
    for k in 0..8 {
        let p = 2.0 * (BETA * Z[k]).exp() / zfun(Z[k]);
        let pos = row(1.0, 1.0, tilt(k));
        let neg = row(-1.0, -1.0, tilt(k));
        for _ in 0..2 {
            let mut chunks = Vec::new();
            for j in 0..100 {
                let f = p + if j % 2 == 0 { 0.002 } else { -0.002 };
                chunks.push(std::array::from_fn(|d| f * pos[d] + (1.0 - f) * neg[d]));
            }
            cs.push(chunks);
        }
    }
    let results = jackknife(&cs, 1);
    let val = |key: &str| results.iter().find(|x| x.0 == key).unwrap();
    let exact = (zfun(Z[0]) / zfun(Z[7])).ln();
    assert!((val("L").1 - exact).abs() < 1e-12);
    assert!(val("L_minus_P").2 > 0.0);
    assert!(val("int_minus_plain_z001").2 < 1e-14);
    let g_se = 0.004 / 99.0_f64.sqrt();
    assert!((val("g_int_z001").2 - g_se).abs() < 1e-12);
    println!("two-state exact log ratio {exact:.12}; linear paired-error control {g_se:.12}");
}
fn partial(roots: &[String]) {
    let mut means = [
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
    ];
    for k in 0..8 {
        for r in 0..2 {
            let file = Path::new(&roots[usize::from(r != k % 2)]).join(format!("k{k}-r{r}.tsv"));
            if !file.is_file() {
                continue;
            }
            let chunks = read(&file, k, r);
            let x: Vec<_> = chunks.iter().map(|s| s[1] / CHUNK as f64).collect();
            let n = x.len() as f64;
            let m = x.iter().sum::<f64>() / n;
            let v = x.iter().map(|q| (q - m).powi(2)).sum::<f64>() / (n * (n - 1.));
            means[k].push((m, v));
            println!("completed_node\t{k}\t{r}\t{m:.10}\t{:.10}", v.sqrt());
        }
    }
    for k in 4..8 {
        let lo = &means[7 - k];
        let hi = &means[k];
        if lo.is_empty() || hi.is_empty() {
            continue;
        }
        let mut m = 0.;
        let mut v = 0.;
        for reps in [lo, hi] {
            let n = reps.len() as f64;
            m += reps.iter().map(|a| a.0).sum::<f64>() / n;
            v += reps.iter().map(|a| a.1).sum::<f64>() / (n * n);
        }
        println!(
            "descriptive_g\t{:.2}\t{}\t{}\t{m:.10}\t{:.10}",
            Z[k],
            lo.len(),
            hi.len(),
            v.sqrt()
        );
    }
    println!("decision\tdescriptive_only");
}
fn main() {
    let a = env::args().collect::<Vec<_>>();
    if a.len() == 4 && a[1] == "partial" {
        partial(&a[2..]);
        return;
    }
    if a.len() == 2 && a[1] == "control" {
        control();
        return;
    }
    assert_eq!(a.len(), 3, "usage: reduce desktop laptop | reduce control");
    let mut chunks = Vec::new();
    for k in 0..8 {
        for r in 0..2 {
            let dir = if r == k % 2 { &a[1] } else { &a[2] };
            chunks.push(read(&Path::new(dir).join(format!("k{k}-r{r}.tsv")), k, r));
        }
    }
    let coarse: Vec<Vec<Sums>> = chunks
        .iter()
        .map(|c| {
            c.chunks_exact(2)
                .map(|v| {
                    let mut b = v[0];
                    add(&mut b, v[1]);
                    b
                })
                .collect()
        })
        .collect();
    let primary = jackknife(&chunks, CHUNK);
    let sensitivity = jackknife(&coarse, 2 * CHUNK);
    println!("statistic\tvalue\tse_10500\tse_21000");
    for ((key, v, s), (key2, v2, s2)) in primary.iter().zip(&sensitivity) {
        assert_eq!(key, key2);
        assert!((v - v2).abs() < 1e-8);
        println!("{key}\t{v:.10}\t{s:.10}\t{s2:.10}");
    }
}
