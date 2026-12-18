//! Independent reducer for the YM-N22c G8 measurement.
//!
//! Standard library only. Each .zst stream is read by spawning `zstd -dc`.
//! Changes from the G6 reducer, and choices the documents leave open, are
//! listed in NOTES-g8.md.

use std::env;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

const N: usize = 8;
const N3: usize = N * N * N; // 512 blocks per slice
const REC_SIZE: usize = 76 + 8 * N3; // 4172
const LAG_CAP: usize = 128;
const SEED0: u64 = 6_250_000_000;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Form {
    Sign,
    Clipped,
}

impl Form {
    fn name(self) -> &'static str {
        match self {
            Form::Sign => "sign",
            Form::Clipped => "clipped",
        }
    }
}

struct Marginals {
    m: f64,
    u: f64,
    vs: f64,
}

struct Score {
    form: Form,
    a: f64,
    b: f64,
}

struct Slice {
    w: [f64; 3],
    blocks: Vec<f64>,
}

struct Rec {
    diag: [f64; 3],
    slices: [Slice; 2],
}

struct Chain {
    recs: Vec<Rec>,
}

struct StageSpec {
    s: u64,
    c: u64,
    chains: usize,
    warm: u64,
    draws: u64,
    stride: u64,
    beta: &'static str,
}

struct Kahan {
    sum: f64,
    c: f64,
}

impl Kahan {
    fn new() -> Self {
        Self { sum: 0.0, c: 0.0 }
    }
    fn add(&mut self, x: f64) {
        let y = x - self.c;
        let t = self.sum + y;
        self.c = (t - self.sum) - y;
        self.sum = t;
    }
    fn total(&self) -> f64 {
        self.sum
    }
}

struct SeriesSummary {
    mean: f64,
    /// Unbiased variance of contiguous batch means at the two batch lengths.
    batch_var: [f64; 2],
}

struct Pooled {
    mean: f64,
    se: f64,
    se_pairs: f64,
    se_batch: [f64; 2],
}

enum Ac {
    Constant,
    Censored,
    Tau(f64),
}

fn die(msg: &str) -> ! {
    eprintln!("error: {msg}");
    std::process::exit(1);
}

fn usage() -> ! {
    die(
        "usage:\n  \
         reduce_independent_g8 marginal RAW c\n  \
         reduce_independent_g8 fit RAW MARGINAL_C1_FILE\n  \
         reduce_independent_g8 pilot RAW MARGINAL_C1_FILE FIT_FILE\n  \
         reduce_independent_g8 full RAW B MARGINAL_C1_FILE MARGINAL_C0_FILE FIT_FILE",
    );
}

fn fmt17(x: f64) -> String {
    format!("{:.16e}", x)
}

fn fmt_coef(x: f64) -> String {
    const NAMES: &[(f64, &str)] = &[
        (0.0, "0"),
        (0.125, "0.125"),
        (0.25, "0.25"),
        (0.5, "0.5"),
        (0.75, "0.75"),
        (1.0, "1"),
        (1.5, "1.5"),
        (2.0, "2"),
        (3.0, "3"),
    ];
    for &(v, s) in NAMES {
        if x == v {
            return s.to_string();
        }
    }
    format!("{}", x)
}

const A_GRID: [f64; 8] = [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0];
const B_GRID: [f64; 6] = [0.0, 0.125, 0.25, 0.5, 0.75, 1.0];

fn on_grid(x: f64, grid: &[f64]) -> bool {
    grid.iter().any(|&g| g == x)
}

fn stage_marginal(c: u64) -> StageSpec {
    if c == 1 {
        StageSpec {
            s: 1,
            c: 1,
            chains: 8,
            warm: 4096,
            draws: 512,
            stride: 8,
            beta: "2.4108",
        }
    } else if c == 0 {
        StageSpec {
            s: 1,
            c: 0,
            chains: 8,
            warm: 2,
            draws: 256,
            stride: 1,
            beta: "0",
        }
    } else {
        die("marginal coupling c must be 0 or 1");
    }
}

fn stage_fit() -> StageSpec {
    StageSpec {
        s: 2,
        c: 1,
        chains: 8,
        warm: 4096,
        draws: 512,
        stride: 8,
        beta: "2.4108",
    }
}

fn stage_pilot() -> StageSpec {
    StageSpec {
        s: 3,
        c: 1,
        chains: 8,
        warm: 4096,
        draws: 1024,
        stride: 8,
        beta: "2.4108",
    }
}

fn stage_haar() -> StageSpec {
    StageSpec {
        s: 4,
        c: 0,
        chains: 16,
        warm: 2,
        draws: 256,
        stride: 1,
        beta: "0",
    }
}

fn stage_prod(b: u64) -> StageSpec {
    let warm = 4096u64.max(
        32u64
            .checked_mul(b)
            .unwrap_or_else(|| die("32*B overflow")),
    );
    let draws = 1024u64.max(
        16u64
            .checked_mul(b)
            .unwrap_or_else(|| die("16*B overflow")),
    );
    StageSpec {
        s: 5,
        c: 1,
        chains: 384,
        warm,
        draws,
        stride: 8,
        beta: "2.4108",
    }
}

fn expected_header(spec: &StageSpec, j: u64) -> String {
    let seed = SEED0 + 100_000 * spec.c + 1000 * spec.s + j;
    // Hot when floor(j/2) is even. Adjacent chains are one pair and share a start.
    let start = if (j / 2) % 2 == 0 { "hot" } else { "cold" };
    format!(
        "N20v1 n=8 beta={} seed={} start={} warm={} draws={} stride={}",
        spec.beta, seed, start, spec.warm, spec.draws, spec.stride
    )
}

fn chain_path(raw: &str, spec: &StageSpec, j: usize) -> PathBuf {
    Path::new(raw).join(format!("s{}-n8-c{}-j{:03}.zst", spec.s, spec.c, j))
}

fn decompress(path: &Path) -> Vec<u8> {
    let out = Command::new("zstd")
        .arg("-dc")
        .arg(path)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .unwrap_or_else(|e| die(&format!("failed to spawn zstd for {}: {e}", path.display())));
    if !out.status.success() {
        die(&format!(
            "zstd -dc {} failed: {}",
            path.display(),
            String::from_utf8_lossy(&out.stderr).trim()
        ));
    }
    out.stdout
}

fn read_u32(buf: &[u8], off: usize) -> u32 {
    u32::from_le_bytes(buf[off..off + 4].try_into().unwrap())
}

fn read_f64(buf: &[u8], off: usize) -> f64 {
    f64::from_le_bytes(buf[off..off + 8].try_into().unwrap())
}

fn read_f32_as_f64(buf: &[u8], off: usize) -> f64 {
    f32::from_le_bytes(buf[off..off + 4].try_into().unwrap()) as f64
}

fn load_chain(raw: &str, spec: &StageSpec, j: usize) -> Chain {
    let path = chain_path(raw, spec, j);
    let bytes = decompress(&path);
    let nl = bytes
        .iter()
        .position(|&b| b == b'\n')
        .unwrap_or_else(|| die(&format!("missing header newline in {}", path.display())));
    let line = std::str::from_utf8(&bytes[..nl])
        .unwrap_or_else(|_| die(&format!("header is not UTF-8 in {}", path.display())));
    let expect = expected_header(spec, j as u64);
    if line != expect {
        die(&format!(
            "header mismatch in {}\n  got:      {line}\n  expected: {expect}",
            path.display()
        ));
    }
    let body = &bytes[nl + 1..];
    let draws = spec.draws as usize;
    if body.len() != REC_SIZE * draws {
        die(&format!(
            "record byte count in {} is {}, expected {} records of {REC_SIZE} bytes",
            path.display(),
            body.len(),
            draws
        ));
    }
    let mut recs = Vec::with_capacity(draws);
    for i in 0..draws {
        let rec = &body[i * REC_SIZE..(i + 1) * REC_SIZE];
        let counter = read_u32(rec, 0);
        // Measurement i is taken after the warm-up and after (i+1) stride blocks.
        let expect_c = spec
            .warm
            .checked_add(
                (i as u64 + 1)
                    .checked_mul(spec.stride)
                    .unwrap_or_else(|| die("stride counter overflow")),
            )
            .unwrap_or_else(|| die("update counter overflow"));
        if expect_c > u32::MAX as u64 || counter != expect_c as u32 {
            die(&format!(
                "update counter mismatch in {} draw {i}: got {counter}, expected {expect_c}",
                path.display()
            ));
        }
        let mut diag = [0.0; 3];
        for d in 0..3 {
            diag[d] = read_f64(rec, 4 + 8 * d);
            if !diag[d].is_finite() {
                die(&format!(
                    "non-finite diagnostic {d} in {} draw {i}",
                    path.display()
                ));
            }
        }
        let mut slices: [Slice; 2] = [
            Slice {
                w: [0.0; 3],
                blocks: Vec::new(),
            },
            Slice {
                w: [0.0; 3],
                blocks: Vec::new(),
            },
        ];
        let mut off = 28; // 4 + 3*8
        for s in 0..2 {
            for a in 0..3 {
                let w = read_f64(rec, off);
                off += 8;
                if !w.is_finite() {
                    die(&format!(
                        "non-finite winding in {} draw {i} slice {s} axis {a}",
                        path.display()
                    ));
                }
                slices[s].w[a] = w;
            }
            slices[s].blocks = Vec::with_capacity(N3);
            for bi in 0..N3 {
                let b = read_f32_as_f64(rec, off);
                off += 4;
                if !b.is_finite() {
                    die(&format!(
                        "non-finite block in {} draw {i} slice {s} block {bi}",
                        path.display()
                    ));
                }
                if b.abs() > 1.000001 {
                    die(&format!(
                        "block magnitude {} exceeds 1.000001 in {} draw {i} slice {s} block {bi}",
                        fmt17(b),
                        path.display()
                    ));
                }
                slices[s].blocks.push(b);
            }
        }
        if off != REC_SIZE {
            die("internal record size error");
        }
        recs.push(Rec { diag, slices });
    }
    Chain { recs }
}

fn parse_f64_token(tok: &str, what: &str) -> f64 {
    let v: f64 = if let Some((n, d)) = tok.split_once('/') {
        let nv: f64 = n
            .parse()
            .unwrap_or_else(|_| die(&format!("bad numerator in {what}: {tok}")));
        let dv: f64 = d
            .parse()
            .unwrap_or_else(|_| die(&format!("bad denominator in {what}: {tok}")));
        if dv == 0.0 {
            die(&format!("zero denominator in {what}: {tok}"));
        }
        nv / dv
    } else {
        tok.parse()
            .unwrap_or_else(|_| die(&format!("bad number in {what}: {tok}")))
    };
    if !v.is_finite() {
        die(&format!("non-finite number in {what}: {tok}"));
    }
    v
}

fn load_marginal(path: &str, expect_c: u32) -> Marginals {
    let text = fs::read_to_string(path)
        .unwrap_or_else(|e| die(&format!("cannot read marginal {path}: {e}")));
    let lines: Vec<&str> = text
        .lines()
        .map(|l| l.trim())
        .filter(|l| !l.is_empty())
        .collect();
    if lines.len() != 4 {
        die(&format!(
            "marginal {path} should have 4 non-empty lines, found {}",
            lines.len()
        ));
    }
    let expect_h = format!("N22 marginal n=8 c={expect_c}");
    if lines[0] != expect_h {
        die(&format!(
            "marginal header mismatch in {path}\n  got:      {}\n  expected: {expect_h}",
            lines[0]
        ));
    }
    let m = keyed(lines[1], "m", path);
    let u = keyed(lines[2], "u", path);
    let vs = keyed(lines[3], "vs", path);
    Marginals { m, u, vs }
}

fn keyed(line: &str, key: &str, path: &str) -> f64 {
    let mut it = line.split_whitespace();
    let k = it
        .next()
        .unwrap_or_else(|| die(&format!("empty line in {path}")));
    if k != key {
        die(&format!("expected line `{key}` in {path}, got `{line}`"));
    }
    let v = it
        .next()
        .unwrap_or_else(|| die(&format!("missing value for {key} in {path}")));
    if it.next().is_some() {
        die(&format!("extra tokens on {key} line in {path}"));
    }
    parse_f64_token(v, &format!("{key} in {path}"))
}

fn parse_form(tok: &str, path: &str) -> Form {
    // The G8 producer writes the form as a number (0 = sign, 1 = clipped).
    // Names are still accepted. Any token that parses as an f64 equal to
    // 0 or 1 counts as that number ("0", "0.0", "1", "1.0").
    match tok {
        "sign" => return Form::Sign,
        "clipped" => return Form::Clipped,
        _ => {}
    }
    match tok.parse::<f64>() {
        Ok(v) if v == 0.0 => Form::Sign,
        Ok(v) if v == 1.0 => Form::Clipped,
        _ => die(&format!("unknown score form `{tok}` in {path}")),
    }
}

fn load_fit(path: &str) -> (Score, f64, Score, f64) {
    let text =
        fs::read_to_string(path).unwrap_or_else(|e| die(&format!("cannot read fit {path}: {e}")));
    let lines: Vec<&str> = text
        .lines()
        .map(|l| l.trim())
        .filter(|l| !l.is_empty())
        .collect();
    if lines.len() != 3 {
        die(&format!(
            "fit {path} should have 3 non-empty lines, found {}",
            lines.len()
        ));
    }
    if lines[0] != "N22 fit n=8" {
        die(&format!(
            "fit header mismatch in {path}\n  got:      {}\n  expected: N22 fit n=8",
            lines[0]
        ));
    }
    let joint = parse_score_line(lines[1], "joint", path, false);
    let winding = parse_score_line(lines[2], "winding", path, true);
    (joint.0, joint.1, winding.0, winding.1)
}

fn parse_score_line(line: &str, key: &str, path: &str, winding: bool) -> (Score, f64) {
    let tok: Vec<&str> = line.split_whitespace().collect();
    if tok.len() != 5 {
        die(&format!("expected `{key} <form> <a> <b> <w>` in {path}, got `{line}`"));
    }
    if tok[0] != key {
        die(&format!("expected {key} line in {path}, got `{line}`"));
    }
    let form = parse_form(tok[1], path);
    let a = parse_f64_token(tok[2], &format!("a in {path}"));
    let b = parse_f64_token(tok[3], &format!("b in {path}"));
    let w = parse_f64_token(tok[4], &format!("w in {path}"));
    if !on_grid(a, &A_GRID) {
        die(&format!("coefficient a={a} is not on the registered grid ({path})"));
    }
    if !on_grid(b, &B_GRID) {
        die(&format!("coefficient b={b} is not on the registered grid ({path})"));
    }
    if winding && b != 0.0 {
        die(&format!("winding comparator must have b=0, got {b} in {path}"));
    }
    (Score { form, a, b }, w)
}

fn require_positive_vs(vs: f64, why: &str) {
    if !(vs > 0.0) {
        die(&format!("v_s must be positive for {why}, got {}", fmt17(vs)));
    }
}

fn midpoint_median(xs: &mut [f64]) -> f64 {
    if xs.is_empty() {
        die("median of an empty sample");
    }
    xs.sort_by(|a, b| {
        a.partial_cmp(b)
            .unwrap_or_else(|| die("non-finite value in a median sample"))
    });
    let n = xs.len();
    if n % 2 == 1 {
        xs[n / 2]
    } else {
        0.5 * (xs[n / 2 - 1] + xs[n / 2])
    }
}

fn mean_blocks(x: &[f64], y: &[f64], m: f64) -> f64 {
    let mut acc = Kahan::new();
    for i in 0..x.len() {
        acc.add((x[i] - m) * (y[i] - m));
    }
    acc.total() / x.len() as f64
}

fn h_indicator(x: &[f64], y: &[f64], m: f64, u: f64) -> f64 {
    if mean_blocks(x, y, m) > u {
        1.0
    } else {
        0.0
    }
}

fn z_triple(w: &[f64; 3], form: Form, vs: f64) -> [f64; 3] {
    let mut z = [0.0; 3];
    for j in 0..3 {
        z[j] = match form {
            Form::Sign => {
                if w[j] > 0.0 {
                    1.0
                } else if w[j] < 0.0 {
                    -1.0
                } else {
                    0.0
                }
            }
            Form::Clipped => {
                let r = w[j] / vs;
                let c = if r > 2.0 {
                    2.0
                } else if r < -2.0 {
                    -2.0
                } else {
                    r
                };
                c / 2.0
            }
        };
    }
    z
}

fn dot3(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]) / 3.0
}

/// F, then the swap D, for boundary pairs (x1,y1) and (x2,y2).
fn swap_d(x1: &Slice, y1: &Slice, x2: &Slice, y2: &Slice, score: &Score, marg: &Marginals) -> f64 {
    let zx1 = z_triple(&x1.w, score.form, marg.vs);
    let zy1 = z_triple(&y1.w, score.form, marg.vs);
    let zx2 = z_triple(&x2.w, score.form, marg.vs);
    let zy2 = z_triple(&y2.w, score.form, marg.vs);
    let h11 = if score.b == 0.0 {
        0.0
    } else {
        h_indicator(&x1.blocks, &y1.blocks, marg.m, marg.u)
    };
    let h22 = if score.b == 0.0 {
        0.0
    } else {
        h_indicator(&x2.blocks, &y2.blocks, marg.m, marg.u)
    };
    let h12 = if score.b == 0.0 {
        0.0
    } else {
        h_indicator(&x1.blocks, &y2.blocks, marg.m, marg.u)
    };
    let h21 = if score.b == 0.0 {
        0.0
    } else {
        h_indicator(&x2.blocks, &y1.blocks, marg.m, marg.u)
    };
    let f11 = score.a * dot3(&zx1, &zy1) + score.b * h11;
    let f22 = score.a * dot3(&zx2, &zy2) + score.b * h22;
    let f12 = score.a * dot3(&zx1, &zy2) + score.b * h12;
    let f21 = score.a * dot3(&zx2, &zy1) + score.b * h21;
    0.5 * (f11 + f22 - f12 - f21)
}

fn affinity(d: f64) -> (f64, f64) {
    let w = (-d).exp();
    let s = d.sinh();
    if !w.is_finite() || !s.is_finite() {
        die(&format!(
            "non-finite affinity W={} S={} from D={}",
            fmt17(w),
            fmt17(s),
            fmt17(d)
        ));
    }
    (w, s)
}

fn adjacent_d(ca: &Chain, cb: &Chain, t: usize, score: &Score, marg: &Marginals) -> f64 {
    let a = &ca.recs[t];
    let b = &cb.recs[t];
    // Same-chain equilibrium boundaries: (X, Y) = (slice 0, slice n/2).
    swap_d(
        &a.slices[0],
        &a.slices[1],
        &b.slices[0],
        &b.slices[1],
        score,
        marg,
    )
}

fn product_d(ch: &[Chain; 4], t: usize, score: &Score, marg: &Marginals) -> f64 {
    // (X_A, Y_B), (X_C, Y_D).
    swap_d(
        &ch[0].recs[t].slices[0],
        &ch[1].recs[t].slices[1],
        &ch[2].recs[t].slices[0],
        &ch[3].recs[t].slices[1],
        score,
        marg,
    )
}

fn ws_from_d_series(ds: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let mut ws = Vec::with_capacity(ds.len());
    let mut ss = Vec::with_capacity(ds.len());
    for &d in ds {
        let (w, s) = affinity(d);
        ws.push(w);
        ss.push(s);
    }
    (ws, ss)
}

fn adjacent_ds(ca: &Chain, cb: &Chain, score: &Score, marg: &Marginals) -> Vec<f64> {
    let n = ca.recs.len();
    if cb.recs.len() != n {
        die("paired chains have different draw counts");
    }
    (0..n)
        .map(|t| adjacent_d(ca, cb, t, score, marg))
        .collect()
}

fn kahan_mean(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        die("mean of an empty sample");
    }
    let mut acc = Kahan::new();
    for &x in xs {
        acc.add(x);
    }
    acc.total() / xs.len() as f64
}

fn se_of_mean(xs: &[f64]) -> f64 {
    let n = xs.len();
    if n < 2 {
        die("standard error needs at least two pair means");
    }
    let mean = kahan_mean(xs);
    let mut ss = Kahan::new();
    for &x in xs {
        let d = x - mean;
        ss.add(d * d);
    }
    let var = ss.total() / (n as f64 - 1.0);
    if var < 0.0 {
        die("negative sample variance");
    }
    (var / n as f64).sqrt()
}

fn summarize_series(series: &[f64], lengths: [usize; 2]) -> SeriesSummary {
    let mean = kahan_mean(series);
    let n = series.len();
    let mut batch_var = [0.0; 2];
    for (k, &l) in lengths.iter().enumerate() {
        if l == 0 || n < 2 * l {
            die(&format!(
                "batch length {l} does not yield two batches in a series of {n}"
            ));
        }
        let nb = n / l;
        let mut means = vec![0.0; nb];
        for q in 0..nb {
            let start = q * l;
            means[q] = kahan_mean(&series[start..start + l]);
        }
        let bm = kahan_mean(&means);
        let mut ss = Kahan::new();
        for &m in &means {
            let d = m - bm;
            ss.add(d * d);
        }
        let var = ss.total() / (nb as f64 - 1.0);
        if var < 0.0 {
            die("negative batch variance");
        }
        batch_var[k] = var;
    }
    SeriesSummary { mean, batch_var }
}

fn pool(items: &[SeriesSummary], n_batches: [usize; 2]) -> Pooled {
    if items.len() < 2 {
        die("pooling needs at least two series");
    }
    let means: Vec<f64> = items.iter().map(|s| s.mean).collect();
    let mean = kahan_mean(&means);
    let se_pairs = se_of_mean(&means);
    let p = items.len() as f64;
    let mut se_batch = [0.0; 2];
    for k in 0..2 {
        let mut acc = Kahan::new();
        for it in items {
            acc.add(it.batch_var[k]);
        }
        let var_pool = acc.total() / p;
        let nb = n_batches[k] as f64;
        se_batch[k] = (var_pool / (nb * p)).sqrt();
    }
    let se = se_pairs.max(se_batch[0]).max(se_batch[1]);
    Pooled {
        mean,
        se,
        se_pairs,
        se_batch,
    }
}

fn is_constant(series: &[f64]) -> bool {
    series.iter().all(|&v| v == series[0])
}

/// Paired-lag integrated autocorrelation time, Sokal normalization.
///
/// Γ_k = γ_{2k-1} + γ_{2k} for k = 1..=64, so k = 64 is lags (127, 128).
/// γ uses a common divisor (the raw sum); the divisor cancels in ρ = γ/γ_0,
/// which is the 1/n convention rather than 1/(n-t). The first nonpositive Γ
/// closes the window and is not included in the sum. τ = 1/2 + Σ ρ_t over the
/// included lags. A series that never goes nonpositive inside the cap is censored.
fn autocorr(series: &[f64]) -> Ac {
    if series.len() <= LAG_CAP {
        die(&format!(
            "series length {} is not longer than the autocorrelation cap {LAG_CAP}",
            series.len()
        ));
    }
    if is_constant(series) {
        return Ac::Constant;
    }
    let n = series.len();
    let mean = kahan_mean(series);
    let dev: Vec<f64> = series.iter().map(|v| v - mean).collect();
    let mut c = vec![0.0; LAG_CAP + 1];
    for t in 0..=LAG_CAP {
        let mut acc = Kahan::new();
        for i in 0..(n - t) {
            acc.add(dev[i] * dev[i + t]);
        }
        c[t] = acc.total();
    }
    if c[0] == 0.0 {
        return Ac::Constant;
    }
    let mut k_star: Option<usize> = None;
    for k in 1..=(LAG_CAP / 2) {
        let gamma = c[2 * k - 1] + c[2 * k];
        if gamma <= 0.0 {
            k_star = Some(k);
            break;
        }
    }
    let Some(k_star) = k_star else {
        return Ac::Censored;
    };
    let mut sum_rho = 0.0;
    let tmax = 2 * k_star - 2;
    for t in 1..=tmax {
        sum_rho += c[t] / c[0];
    }
    Ac::Tau(0.5 + sum_rho)
}

fn least_power_of_two_at_least(x: f64) -> u64 {
    if !(x.is_finite() && x > 0.0) {
        die(&format!("cannot round batch size {}", fmt17(x)));
    }
    let mut p = 1u64;
    while (p as f64) < x {
        if p > (1u64 << 62) {
            die("batch size power of two overflowed");
        }
        p *= 2;
    }
    p
}

struct DrawDots {
    dot_sign: [f64; 4],
    dot_clip: [f64; 4],
    h: [f64; 4],
}

fn four_dots(x1: &Slice, y1: &Slice, x2: &Slice, y2: &Slice, form: Form, vs: f64) -> [f64; 4] {
    let zx1 = z_triple(&x1.w, form, vs);
    let zy1 = z_triple(&y1.w, form, vs);
    let zx2 = z_triple(&x2.w, form, vs);
    let zy2 = z_triple(&y2.w, form, vs);
    [
        dot3(&zx1, &zy1),
        dot3(&zx2, &zy2),
        dot3(&zx1, &zy2),
        dot3(&zx2, &zy1),
    ]
}

fn draw_dots(x1: &Slice, y1: &Slice, x2: &Slice, y2: &Slice, marg: &Marginals) -> DrawDots {
    let h = [
        h_indicator(&x1.blocks, &y1.blocks, marg.m, marg.u),
        h_indicator(&x2.blocks, &y2.blocks, marg.m, marg.u),
        h_indicator(&x1.blocks, &y2.blocks, marg.m, marg.u),
        h_indicator(&x2.blocks, &y1.blocks, marg.m, marg.u),
    ];
    DrawDots {
        dot_sign: four_dots(x1, y1, x2, y2, Form::Sign, marg.vs),
        dot_clip: four_dots(x1, y1, x2, y2, Form::Clipped, marg.vs),
        h,
    }
}

fn mean_w_of(pairs: &[Vec<DrawDots>], form: Form, a: f64, b: f64) -> f64 {
    let mut acc_pairs = Kahan::new();
    for draws in pairs {
        let mut acc = Kahan::new();
        for d in draws {
            let dots = match form {
                Form::Sign => &d.dot_sign,
                Form::Clipped => &d.dot_clip,
            };
            let f11 = a * dots[0] + b * d.h[0];
            let f22 = a * dots[1] + b * d.h[1];
            let f12 = a * dots[2] + b * d.h[2];
            let f21 = a * dots[3] + b * d.h[3];
            let delta = 0.5 * (f11 + f22 - f12 - f21);
            acc.add((-delta).exp());
        }
        acc_pairs.add(acc.total() / draws.len() as f64);
    }
    acc_pairs.total() / pairs.len() as f64
}

struct GridPick {
    form: Form,
    a: f64,
    b: f64,
    w: f64,
}

fn pick_min(cands: &[(Form, f64, f64, f64)]) -> GridPick {
    let mut min_w = f64::INFINITY;
    for c in cands {
        if c.3 < min_w {
            min_w = c.3;
        }
    }
    if !min_w.is_finite() {
        die("score grid produced a non-finite affinity");
    }
    for c in cands {
        if c.3 - min_w <= 1e-12 {
            return GridPick {
                form: c.0,
                a: c.1,
                b: c.2,
                w: c.3,
            };
        }
    }
    die("empty score grid");
}

fn mode_marginal(raw: &str, c: u64) {
    let spec = stage_marginal(c);
    let mut sum_m = Kahan::new();
    let mut n_m: u64 = 0;
    let mut abs_w: Vec<f64> = Vec::new();
    for j in 0..4 {
        let ch = load_chain(raw, &spec, j);
        for rec in &ch.recs {
            for sl in &rec.slices {
                for &b in &sl.blocks {
                    sum_m.add(b);
                    n_m += 1;
                }
                for &w in &sl.w {
                    abs_w.push(w.abs());
                }
            }
        }
    }
    // Validate the u-chains even though their windings do not enter v_s.
    let mut covs: Vec<f64> = Vec::new();
    let m = sum_m.total() / n_m as f64;
    for (ja, jb) in [(4usize, 5usize), (6usize, 7usize)] {
        let ca = load_chain(raw, &spec, ja);
        let cb = load_chain(raw, &spec, jb);
        if ca.recs.len() != cb.recs.len() {
            die("marginal pair has unequal draw counts");
        }
        for t in 0..ca.recs.len() {
            covs.push(mean_blocks(
                &ca.recs[t].slices[0].blocks,
                &cb.recs[t].slices[1].blocks,
                m,
            ));
            covs.push(mean_blocks(
                &cb.recs[t].slices[0].blocks,
                &ca.recs[t].slices[1].blocks,
                m,
            ));
        }
    }
    let u = midpoint_median(&mut covs);
    let vs = midpoint_median(&mut abs_w);
    println!("m {}", fmt17(m));
    println!("u {}", fmt17(u));
    println!("vs {}", fmt17(vs));
}

fn training_pairs(raw: &str, spec: &StageSpec, marg: &Marginals) -> Vec<Vec<DrawDots>> {
    let mut pairs = Vec::new();
    let nq = spec.chains / 4;
    for q in 0..nq {
        let ch = [
            load_chain(raw, spec, 4 * q),
            load_chain(raw, spec, 4 * q + 1),
            load_chain(raw, spec, 4 * q + 2),
            load_chain(raw, spec, 4 * q + 3),
        ];
        for lp in 0..2 {
            let ca = &ch[2 * lp];
            let cb = &ch[2 * lp + 1];
            let mut draws = Vec::with_capacity(ca.recs.len());
            for t in 0..ca.recs.len() {
                draws.push(draw_dots(
                    &ca.recs[t].slices[0],
                    &ca.recs[t].slices[1],
                    &cb.recs[t].slices[0],
                    &cb.recs[t].slices[1],
                    marg,
                ));
            }
            pairs.push(draws);
        }
    }
    pairs
}

fn mode_fit(raw: &str, marginal_path: &str) {
    let marg = load_marginal(marginal_path, 1);
    require_positive_vs(marg.vs, "the clipped arm of the score grid");
    let spec = stage_fit();
    let pairs = training_pairs(raw, &spec, &marg);
    if pairs.len() != 4 {
        die("stage 2 must have four training pairs");
    }
    let mut joint_cands = Vec::new();
    for form in [Form::Sign, Form::Clipped] {
        for &a in &A_GRID {
            for &b in &B_GRID {
                let w = mean_w_of(&pairs, form, a, b);
                joint_cands.push((form, a, b, w));
            }
        }
    }
    let mut wind_cands = Vec::new();
    for form in [Form::Sign, Form::Clipped] {
        for &a in &A_GRID {
            let w = mean_w_of(&pairs, form, a, 0.0);
            wind_cands.push((form, a, 0.0, w));
        }
    }
    let joint = pick_min(&joint_cands);
    let wind = pick_min(&wind_cands);
    println!(
        "joint {} {} {} {}",
        joint.form.name(),
        fmt_coef(joint.a),
        fmt_coef(joint.b),
        fmt17(joint.w)
    );
    println!(
        "winding {} {} {} {}",
        wind.form.name(),
        fmt_coef(wind.a),
        fmt_coef(wind.b),
        fmt17(wind.w)
    );
}

fn mode_pilot(raw: &str, marginal_path: &str, fit_path: &str) {
    let marg = load_marginal(marginal_path, 1);
    let (joint, _, wind, _) = load_fit(fit_path);
    if joint.form == Form::Clipped || wind.form == Form::Clipped {
        require_positive_vs(marg.vs, "a clipped score");
    }
    let spec = stage_pilot();
    let trivial = joint.a == 0.0 && joint.b == 0.0;
    let mut taus: Vec<f64> = Vec::new();
    let mut any_censored = false;
    let mut primary_bad = false;
    for q in 0..(spec.chains / 4) {
        let ch = [
            load_chain(raw, &spec, 4 * q),
            load_chain(raw, &spec, 4 * q + 1),
            load_chain(raw, &spec, 4 * q + 2),
            load_chain(raw, &spec, 4 * q + 3),
        ];
        for lp in 0..2 {
            let ds_j = adjacent_ds(&ch[2 * lp], &ch[2 * lp + 1], &joint, &marg);
            let ds_w = adjacent_ds(&ch[2 * lp], &ch[2 * lp + 1], &wind, &marg);
            let (ws_j, _) = ws_from_d_series(&ds_j);
            let (ws_w, _) = ws_from_d_series(&ds_w);
            match autocorr(&ws_j) {
                Ac::Constant => {
                    if !trivial {
                        primary_bad = true;
                    }
                }
                Ac::Censored => any_censored = true,
                Ac::Tau(t) => taus.push(t),
            }
            match autocorr(&ws_w) {
                Ac::Constant => {}
                Ac::Censored => any_censored = true,
                Ac::Tau(t) => taus.push(t),
            }
        }
        for c in &ch {
            for d in 0..3 {
                let series: Vec<f64> = c.recs.iter().map(|r| r.diag[d]).collect();
                match autocorr(&series) {
                    Ac::Constant => {}
                    Ac::Censored => any_censored = true,
                    Ac::Tau(t) => taus.push(t),
                }
            }
        }
    }
    let tau_max = taus.into_iter().fold(0.5_f64, f64::max);
    let b = least_power_of_two_at_least((8.0 * tau_max).max(4.0));
    let eligible = !primary_bad && !any_censored && b <= 64;
    println!("B = {b}");
    println!("{}", if eligible { "ELIGIBLE" } else { "NOT ELIGIBLE" });
}

fn mismatched_h_fraction(pairs_h: &[(usize, usize)]) -> f64 {
    let mut yes: u64 = 0;
    let mut tot: u64 = 0;
    for &(y, t) in pairs_h {
        yes += y as u64;
        tot += t as u64;
    }
    if tot == 0 {
        die("H prevalence has an empty sample");
    }
    yes as f64 / tot as f64
}

fn count_mismatched_h(x1: &Slice, y1: &Slice, x2: &Slice, y2: &Slice, marg: &Marginals) -> (usize, usize) {
    let h12 = h_indicator(&x1.blocks, &y2.blocks, marg.m, marg.u) == 1.0;
    let h21 = h_indicator(&x2.blocks, &y1.blocks, marg.m, marg.u) == 1.0;
    ((h12 as usize) + (h21 as usize), 2)
}

fn null_gate_pass(p_w: &Pooled, p_s: &Pooled) -> bool {
    let s_ok = p_s.mean.abs() <= 0.008_f64.max(3.8 * p_s.se);
    let w_ok = p_w.mean + 3.8 * p_w.se >= 1.0;
    s_ok && w_ok && p_w.se.is_finite() && p_s.se.is_finite()
}

fn mark(ok: bool) -> &'static str {
    if ok {
        "PASS"
    } else {
        "FAIL"
    }
}

fn print_null(name: &str, inst: &str, pw: &Pooled, ps: &Pooled, ok: bool) {
    println!(
        "{name} {inst} mean_W={} se_W={} mean_S={} se_S={} {}",
        fmt17(pw.mean),
        fmt17(pw.se),
        fmt17(ps.mean),
        fmt17(ps.se),
        mark(ok)
    );
}

fn print_hotcold(
    name: &str,
    hot: &[f64],
    cold: &[f64],
    floor: f64,
) -> bool {
    let (mean_h, se_h) = (kahan_mean(hot), se_of_mean(hot));
    let (mean_c, se_c) = (kahan_mean(cold), se_of_mean(cold));
    let se = (se_h * se_h + se_c * se_c).sqrt();
    let diff = (mean_h - mean_c).abs();
    let limit = (3.8 * se).max(floor);
    let ok = diff <= limit && se.is_finite() && diff.is_finite();
    println!(
        "hotcold {name} mean_hot={} mean_cold={} diff={} se={} floor={} limit={} {}",
        fmt17(mean_h),
        fmt17(mean_c),
        fmt17(diff),
        fmt17(se),
        fmt17(floor),
        fmt17(limit),
        mark(ok)
    );
    ok
}

fn print_pooled(kind: &str, p: &Pooled) {
    let lo = p.mean - 3.8 * p.se;
    let hi = p.mean + 3.8 * p.se;
    println!(
        "{kind} mean={} se={} se_pairs={} se_B={} se_2B={} lo={} hi={}",
        fmt17(p.mean),
        fmt17(p.se),
        fmt17(p.se_pairs),
        fmt17(p.se_batch[0]),
        fmt17(p.se_batch[1]),
        fmt17(lo),
        fmt17(hi)
    );
}

fn classify(trivial: bool, gates_ok: bool, mean: f64, se: f64, denom: f64) -> &'static str {
    if trivial {
        return "TRIVIAL";
    }
    if !gates_ok {
        return "INCONCLUSIVE_GATES";
    }
    let line = (-1.0 / denom).exp();
    let lo = mean - 3.8 * se;
    let hi = mean + 3.8 * se;
    if hi < line {
        "EXCLUDES"
    } else if lo > line {
        "WITNESS_ABOVE"
    } else {
        "INCONCLUSIVE_INTERVAL"
    }
}

fn mode_full(raw: &str, b: u64, marg1_path: &str, marg0_path: &str, fit_path: &str) {
    if b == 0 {
        die("B must be a positive integer");
    }
    let marg1 = load_marginal(marg1_path, 1);
    let marg0 = load_marginal(marg0_path, 0);
    let (joint, _, wind, _) = load_fit(fit_path);
    if joint.form == Form::Clipped || wind.form == Form::Clipped {
        require_positive_vs(marg1.vs, "a clipped interacting score");
        require_positive_vs(marg0.vs, "a clipped Haar score");
    }
    require_positive_vs(marg1.vs, "normalizing the mean absolute spatial line");
    let trivial = joint.a == 0.0 && joint.b == 0.0;
    let prod = stage_prod(b);
    let haar = stage_haar();
    let lengths_prod = [b as usize, (b as usize).saturating_mul(2)];
    let lengths_haar = [8usize, 16usize];

    // Haar null, adjacent pairs, Haar marginals, batch lengths 8 and 16.
    let mut haar_jw = Vec::new();
    let mut haar_js = Vec::new();
    let mut haar_ww = Vec::new();
    let mut haar_ws = Vec::new();
    let mut haar_h: Vec<(usize, usize)> = Vec::new();
    for q in 0..(haar.chains / 4) {
        let ch = [
            load_chain(raw, &haar, 4 * q),
            load_chain(raw, &haar, 4 * q + 1),
            load_chain(raw, &haar, 4 * q + 2),
            load_chain(raw, &haar, 4 * q + 3),
        ];
        for lp in 0..2 {
            let ca = &ch[2 * lp];
            let cb = &ch[2 * lp + 1];
            let dj = adjacent_ds(ca, cb, &joint, &marg0);
            let dw = adjacent_ds(ca, cb, &wind, &marg0);
            let (jw, js) = ws_from_d_series(&dj);
            let (ww, ws) = ws_from_d_series(&dw);
            haar_jw.push(summarize_series(&jw, lengths_haar));
            haar_js.push(summarize_series(&js, lengths_haar));
            haar_ww.push(summarize_series(&ww, lengths_haar));
            haar_ws.push(summarize_series(&ws, lengths_haar));
            let mut hy = 0;
            let mut ht = 0;
            for t in 0..ca.recs.len() {
                let (y, tot) = count_mismatched_h(
                    &ca.recs[t].slices[0],
                    &ca.recs[t].slices[1],
                    &cb.recs[t].slices[0],
                    &cb.recs[t].slices[1],
                    &marg0,
                );
                hy += y;
                ht += tot;
            }
            haar_h.push((hy, ht));
        }
    }
    let haar_jw_p = pool(&haar_jw, [haar.draws as usize / 8, haar.draws as usize / 16]);
    let haar_js_p = pool(&haar_js, [haar.draws as usize / 8, haar.draws as usize / 16]);
    let haar_ww_p = pool(&haar_ww, [haar.draws as usize / 8, haar.draws as usize / 16]);
    let haar_ws_p = pool(&haar_ws, [haar.draws as usize / 8, haar.draws as usize / 16]);
    let haar_prev = mismatched_h_fraction(&haar_h);
    let haar_h_ok = (0.30..=0.70).contains(&haar_prev);
    let haar_j_ok = null_gate_pass(&haar_jw_p, &haar_js_p);
    let haar_w_ok = null_gate_pass(&haar_ww_p, &haar_ws_p);

    // Production, four chains at a time: two adjacent pairs plus one product quadruple.
    let mut prod_j = Vec::new();
    let mut prod_w = Vec::new();
    let mut prod_d = Vec::new();
    let mut hot_j = Vec::new();
    let mut cold_j = Vec::new();
    let mut hot_w = Vec::new();
    let mut cold_w = Vec::new();
    let mut hot_neutral = Vec::new();
    let mut cold_neutral = Vec::new();
    let mut hot_temp = Vec::new();
    let mut cold_temp = Vec::new();
    let mut hot_spat = Vec::new();
    let mut cold_spat = Vec::new();
    let mut prod_jw = Vec::new();
    let mut prod_js = Vec::new();
    let mut prod_ww = Vec::new();
    let mut prod_ws = Vec::new();
    let mut prod_h: Vec<(usize, usize)> = Vec::new();
    let n_batches = [
        prod.draws as usize / lengths_prod[0],
        prod.draws as usize / lengths_prod[1],
    ];
    for q in 0..(prod.chains / 4) {
        let ch = [
            load_chain(raw, &prod, 4 * q),
            load_chain(raw, &prod, 4 * q + 1),
            load_chain(raw, &prod, 4 * q + 2),
            load_chain(raw, &prod, 4 * q + 3),
        ];
        for lp in 0..2 {
            let ca = &ch[2 * lp];
            let cb = &ch[2 * lp + 1];
            let dj = adjacent_ds(ca, cb, &joint, &marg1);
            let dw = adjacent_ds(ca, cb, &wind, &marg1);
            let (jw, _) = ws_from_d_series(&dj);
            let (ww, _) = ws_from_d_series(&dw);
            let delta: Vec<f64> = jw.iter().zip(ww.iter()).map(|(a, b)| a - b).collect();
            let sj = summarize_series(&jw, lengths_prod);
            let sw = summarize_series(&ww, lengths_prod);
            let sd = summarize_series(&delta, lengths_prod);
            let pindex = 2 * q + lp;
            let hot = pindex % 2 == 0;
            if hot {
                hot_j.push(sj.mean);
                hot_w.push(sw.mean);
            } else {
                cold_j.push(sj.mean);
                cold_w.push(sw.mean);
            }
            prod_j.push(sj);
            prod_w.push(sw);
            prod_d.push(sd);
            let mut dn = [0.0; 3];
            for which in 0..3 {
                let mut acc = Kahan::new();
                for t in 0..ca.recs.len() {
                    acc.add(0.5 * (ca.recs[t].diag[which] + cb.recs[t].diag[which]));
                }
                dn[which] = acc.total() / ca.recs.len() as f64;
            }
            let spatial = dn[2] / marg1.vs;
            if hot {
                hot_temp.push(dn[0]);
                hot_neutral.push(dn[1]);
                hot_spat.push(spatial);
            } else {
                cold_temp.push(dn[0]);
                cold_neutral.push(dn[1]);
                cold_spat.push(spatial);
            }
        }
        let mut dj = Vec::with_capacity(ch[0].recs.len());
        let mut dw = Vec::with_capacity(ch[0].recs.len());
        let mut hy = 0;
        let mut ht = 0;
        for t in 0..ch[0].recs.len() {
            dj.push(product_d(&ch, t, &joint, &marg1));
            dw.push(product_d(&ch, t, &wind, &marg1));
            let (y, tot) = count_mismatched_h(
                &ch[0].recs[t].slices[0],
                &ch[1].recs[t].slices[1],
                &ch[2].recs[t].slices[0],
                &ch[3].recs[t].slices[1],
                &marg1,
            );
            hy += y;
            ht += tot;
        }
        let (jw, js) = ws_from_d_series(&dj);
        let (ww, ws) = ws_from_d_series(&dw);
        prod_jw.push(summarize_series(&jw, lengths_prod));
        prod_js.push(summarize_series(&js, lengths_prod));
        prod_ww.push(summarize_series(&ww, lengths_prod));
        prod_ws.push(summarize_series(&ws, lengths_prod));
        prod_h.push((hy, ht));
    }
    let prod_jw_p = pool(&prod_jw, n_batches);
    let prod_js_p = pool(&prod_js, n_batches);
    let prod_ww_p = pool(&prod_ww, n_batches);
    let prod_ws_p = pool(&prod_ws, n_batches);
    let prod_prev = mismatched_h_fraction(&prod_h);
    let prod_h_ok = (0.30..=0.70).contains(&prod_prev);
    let prod_j_ok = null_gate_pass(&prod_jw_p, &prod_js_p);
    let prod_w_ok = null_gate_pass(&prod_ww_p, &prod_ws_p);

    let joint_p = pool(&prod_j, n_batches);
    let wind_p = pool(&prod_w, n_batches);
    let delta_p = pool(&prod_d, n_batches);

    let b_ok = b <= 64;
    let half = 3.8 * joint_p.se;
    let precision_ok = if trivial {
        true
    } else {
        joint_p.se.is_finite() && joint_p.se > 0.0 && half <= 0.006
    };

    println!(
        "records PASS haar_chains={} prod_chains={} draws_haar={} draws_prod={}",
        haar.chains, prod.chains, haar.draws, prod.draws
    );
    print_null("haar", "joint", &haar_jw_p, &haar_js_p, haar_j_ok);
    print_null("haar", "winding", &haar_ww_p, &haar_ws_p, haar_w_ok);
    println!("haar H prevalence={} {}", fmt17(haar_prev), mark(haar_h_ok));
    print_null("product", "joint", &prod_jw_p, &prod_js_p, prod_j_ok);
    print_null("product", "winding", &prod_ww_p, &prod_ws_p, prod_w_ok);
    println!(
        "product H prevalence={} {}",
        fmt17(prod_prev),
        mark(prod_h_ok)
    );
    let hc_j = print_hotcold("joint", &hot_j, &cold_j, 0.008);
    let hc_w = print_hotcold("winding", &hot_w, &cold_w, 0.008);
    let hc_n = print_hotcold("neutral", &hot_neutral, &cold_neutral, 0.002);
    let hc_t = print_hotcold("temporal", &hot_temp, &cold_temp, 0.015);
    let hc_s = print_hotcold("spatial", &hot_spat, &cold_spat, 0.05);
    println!("pilot_B B={b} {}", mark(b_ok));
    println!(
        "precision se={} half_width={} limit=0.006 {}",
        fmt17(joint_p.se),
        fmt17(half),
        mark(precision_ok)
    );
    print_pooled("joint", &joint_p);
    print_pooled("winding", &wind_p);
    print_pooled("paired", &delta_p);

    let gates_ok = haar_j_ok
        && haar_w_ok
        && haar_h_ok
        && prod_j_ok
        && prod_w_ok
        && prod_h_ok
        && hc_j
        && hc_w
        && hc_n
        && hc_t
        && hc_s
        && b_ok
        && precision_ok;
    let primary = classify(trivial, gates_ok, joint_p.mean, joint_p.se, 45.0);
    let descriptive = classify(trivial, gates_ok, joint_p.mean, joint_p.se, 80.0);
    println!("classification: primary 1/45: {primary}; descriptive 1/80: {descriptive}");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        usage();
    }
    match args[1].as_str() {
        "marginal" => {
            if args.len() != 4 {
                usage();
            }
            let c: u64 = args[3]
                .parse()
                .unwrap_or_else(|_| die("marginal c must be 0 or 1"));
            mode_marginal(&args[2], c);
        }
        "fit" => {
            if args.len() != 4 {
                usage();
            }
            mode_fit(&args[2], &args[3]);
        }
        "pilot" => {
            if args.len() != 5 {
                usage();
            }
            mode_pilot(&args[2], &args[3], &args[4]);
        }
        "full" => {
            if args.len() != 7 {
                usage();
            }
            let b: u64 = args[3]
                .parse()
                .unwrap_or_else(|_| die("B must be a positive integer"));
            mode_full(&args[2], b, &args[4], &args[5], &args[6]);
        }
        _ => usage(),
    }
}
