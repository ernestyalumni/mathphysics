//! Independent reducer for the YM-N20b side-six measurement.
//!
//! Specification: the registration's "Operational definitions". Where the
//! N20 design and the registration differ, the registration governs.
//! Input layout: n20-format.md. Constants: the committed marginal files.
//!
//!   reduce_grok RAW_DIR pilot
//!   reduce_grok RAW_DIR full B
//!   reduce_grok RAW_DIR n20 B

use std::env;
use std::io::{BufReader, Read};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};

const N: u32 = 6;
const N3: usize = (N as usize) * (N as usize) * (N as usize);
const RECORD_BYTES: usize = 76 + 8 * N3; // counter, diagnostics, two slices
const _: () = assert!(N3 == 216 && RECORD_BYTES == 1804);
const LAG_CAP: usize = 128;
const Z_CRIT: f64 = 3.8;
const A_COEF: f64 = 1.5; // 3/2
const B_COEF: f64 = 0.125; // 1/8

// marginal-n6-c1.txt (interacting) and marginal-n6-c0.txt (Haar).
const M_C1: f64 = 8.95884617689902130e-1;
const U_C1: f64 = -6.61476627962111564e-6;
const VS_C1: f64 = 1.88246527048978614e1;
const M_C0: f64 = 5.29357776289425930e-1;
const U_C0: f64 = -3.60954057097145056e-6;
const VS_C0: f64 = 9.24938255707963819e0;

const T45_DEN: f64 = 45.0;
const T80_DEN: f64 = 80.0;

#[derive(Clone, Copy)]
struct Marginals {
    m: f64,
    u: f64,
    vs: f64,
}

const INTER: Marginals = Marginals {
    m: M_C1,
    u: U_C1,
    vs: VS_C1,
};
const HAAR: Marginals = Marginals {
    m: M_C0,
    u: U_C0,
    vs: VS_C0,
};

#[derive(Clone, Copy)]
struct Layout {
    /// Chain-number width in the file name.
    digits: usize,
    /// N20 seed formula (true) or N20b seed formula (false).
    n20_seeds: bool,
    /// Stage 5 warm-up and draws follow max(4096, 32B) and max(1024, 16B).
    stage5_depends_on_b: bool,
    prod_chains: u32,
}

const N20B: Layout = Layout {
    digits: 3,
    n20_seeds: false,
    stage5_depends_on_b: false,
    prod_chains: 384,
};
const N20: Layout = Layout {
    digits: 2,
    n20_seeds: true,
    stage5_depends_on_b: true,
    prod_chains: 32,
};

#[derive(Clone, Copy)]
struct Stage {
    s: u32,
    c: u32,
    chains: u32,
    warm: u32,
    draws: u32,
    stride: u32,
}

type Res<T> = Result<T, String>;

fn main() {
    if let Err(e) = run() {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}

fn run() -> Res<()> {
    let mut args = env::args().skip(1);
    let raw = args.next().ok_or_else(usage)?;
    let mode = args.next().ok_or_else(usage)?;
    match mode.as_str() {
        "pilot" => {
            if args.next().is_some() {
                return Err(usage());
            }
            run_pilot(Path::new(&raw), N20B)?;
        }
        "full" => {
            let b = parse_b(args.next())?;
            if args.next().is_some() {
                return Err(usage());
            }
            run_full(Path::new(&raw), N20B, b)?;
        }
        "n20" => {
            let b = parse_b(args.next())?;
            if args.next().is_some() {
                return Err(usage());
            }
            // Pilot step first, then the full reduction on the older layout.
            run_pilot(Path::new(&raw), N20)?;
            run_full(Path::new(&raw), N20, b)?;
        }
        _ => return Err(usage()),
    }
    Ok(())
}

fn usage() -> String {
    "usage: reduce_grok RAW_DIR pilot | reduce_grok RAW_DIR full B | reduce_grok RAW_DIR n20 B".into()
}

fn parse_b(s: Option<String>) -> Res<u32> {
    let s = s.ok_or_else(usage)?;
    let b: u32 = s
        .parse()
        .map_err(|_| format!("B must be a positive integer, found {s}"))?;
    if b == 0 {
        return Err("B must be positive".into());
    }
    Ok(b)
}

fn seed_of(layout: Layout, c: u32, s: u32, j: u32) -> u64 {
    if layout.n20_seeds {
        6_202_600_000 + 1_000_000 * 6 + 100_000 * c as u64 + 1000 * s as u64 + j as u64
    } else {
        6_230_000_000 + 100_000 * c as u64 + 1000 * s as u64 + j as u64
    }
}

fn start_of(j: u32) -> &'static str {
    if (j / 2) % 2 == 0 { "hot" } else { "cold" }
}

fn beta_of(c: u32) -> &'static str {
    if c == 0 { "0" } else { "2.3898" }
}

fn chain_path(dir: &Path, layout: Layout, stage: Stage, j: u32) -> PathBuf {
    let name = if layout.digits == 3 {
        format!("s{}-n6-c{}-j{j:03}.zst", stage.s, stage.c)
    } else {
        format!("s{}-n6-c{}-j{j:02}.zst", stage.s, stage.c)
    };
    dir.join(name)
}

fn expected_header(layout: Layout, stage: Stage, j: u32) -> String {
    format!(
        "N20v1 n=6 beta={} seed={} start={} warm={} draws={} stride={}",
        beta_of(stage.c),
        seed_of(layout, stage.c, stage.s, j),
        start_of(j),
        stage.warm,
        stage.draws,
        stage.stride
    )
}

fn stage3() -> Stage {
    Stage { s: 3, c: 1, chains: 8, warm: 4096, draws: 1024, stride: 8 }
}

fn stage4() -> Stage {
    Stage { s: 4, c: 0, chains: 16, warm: 2, draws: 256, stride: 1 }
}

fn stage5(layout: Layout, b: u32) -> Stage {
    let (warm, draws) = if layout.stage5_depends_on_b {
        let warm = 4096u32.max(32u32.saturating_mul(b));
        let draws = 1024u32.max(16u32.saturating_mul(b));
        (warm, draws)
    } else {
        (4096, 1024)
    };
    Stage {
        s: 5,
        c: 1,
        chains: layout.prod_chains,
        warm,
        draws,
        stride: 8,
    }
}

// --- decompression -------------------------------------------------------

struct Zstd {
    child: Option<Child>,
    reader: Option<BufReader<Box<dyn Read>>>,
    path: String,
}

impl Drop for Zstd {
    fn drop(&mut self) {
        self.reader.take();
        if let Some(mut child) = self.child.take() {
            let _ = child.kill();
            let _ = child.wait();
        }
    }
}

impl Zstd {
    fn open(path: &Path) -> Res<Zstd> {
        let shown = path.display().to_string();
        if !path.is_file() {
            return Err(format!("missing file: {shown}"));
        }
        let mut child = Command::new("zstd")
            .args(["-dc"])
            .arg(path)
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|e| format!("failed to spawn zstd for {shown}: {e}"))?;
        let stdout = child
            .stdout
            .take()
            .ok_or_else(|| format!("zstd stdout missing for {shown}"))?;
        Ok(Zstd {
            child: Some(child),
            reader: Some(BufReader::new(Box::new(stdout))),
            path: shown,
        })
    }

    fn read_exact(&mut self, buf: &mut [u8]) -> Res<bool> {
        let reader = self.reader.as_mut().ok_or("internal: closed reader")?;
        let mut off = 0;
        while off < buf.len() {
            match reader.read(&mut buf[off..]) {
                Ok(0) if off == 0 => return Ok(false),
                Ok(0) => {
                    return Err(format!(
                        "truncated record in {}: got {} of {} bytes",
                        self.path,
                        off,
                        buf.len()
                    ));
                }
                Ok(n) => off += n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(format!("read error in {}: {e}", self.path)),
            }
        }
        Ok(true)
    }

    fn finish(mut self) -> Res<()> {
        self.reader.take();
        let child = self.child.take().ok_or("internal: no child")?;
        let out = child
            .wait_with_output()
            .map_err(|e| format!("wait zstd {}: {e}", self.path))?;
        if !out.status.success() {
            let err = String::from_utf8_lossy(&out.stderr);
            return Err(format!(
                "zstd failed on {} (status {}): {}",
                self.path,
                out.status,
                err.trim()
            ));
        }
        Ok(())
    }
}

fn read_header_line(z: &mut Zstd) -> Res<String> {
    let reader = z.reader.as_mut().ok_or("internal: closed reader")?;
    let mut buf = Vec::new();
    let mut byte = [0u8; 1];
    loop {
        let n = reader
            .read(&mut byte)
            .map_err(|e| format!("header read {}: {e}", z.path))?;
        if n == 0 {
            return Err(format!("truncated header in {}", z.path));
        }
        if byte[0] == b'\n' {
            break;
        }
        if byte[0] == b'\r' {
            return Err(format!("header in {} contains CR; expected a single LF", z.path));
        }
        buf.push(byte[0]);
        if buf.len() > 512 {
            return Err(format!("header in {} is too long", z.path));
        }
    }
    String::from_utf8(buf).map_err(|_| format!("header in {} is not UTF-8", z.path))
}

// --- records -------------------------------------------------------------

struct Slice {
    s: [f64; 3],
    v: [f32; N3],
}

struct Rec {
    counter: u32,
    diag: [f64; 3],
    x: Slice,
    y: Slice,
}

fn take_u32(buf: &[u8], o: &mut usize) -> u32 {
    let b: [u8; 4] = buf[*o..*o + 4].try_into().unwrap();
    *o += 4;
    u32::from_le_bytes(b)
}

fn take_f64(buf: &[u8], o: &mut usize) -> f64 {
    let b: [u8; 8] = buf[*o..*o + 8].try_into().unwrap();
    *o += 8;
    f64::from_le_bytes(b)
}

fn take_f32(buf: &[u8], o: &mut usize) -> f32 {
    let b: [u8; 4] = buf[*o..*o + 4].try_into().unwrap();
    *o += 4;
    f32::from_le_bytes(b)
}

fn parse_slice(buf: &[u8], o: &mut usize) -> Slice {
    let mut s = [0.0; 3];
    for i in 0..3 {
        s[i] = take_f64(buf, o);
    }
    let mut v = [0.0f32; N3];
    for i in 0..N3 {
        v[i] = take_f32(buf, o);
    }
    Slice { s, v }
}

fn parse_record(buf: &[u8]) -> Rec {
    let mut o = 0;
    let counter = take_u32(buf, &mut o);
    let mut diag = [0.0; 3];
    for i in 0..3 {
        diag[i] = take_f64(buf, &mut o);
    }
    let x = parse_slice(buf, &mut o);
    let y = parse_slice(buf, &mut o);
    debug_assert_eq!(o, RECORD_BYTES);
    Rec { counter, diag, x, y }
}

fn validate_record(path: &str, k: u32, rec: &Rec, warm: u32, stride: u32) -> Res<()> {
    let expected = warm as u64 + (k as u64 + 1) * stride as u64;
    if expected > u32::MAX as u64 || rec.counter as u64 != expected {
        return Err(format!(
            "update counter in {path} at draw {k}: found {}, expected {expected} (warm + (k+1)*stride)",
            rec.counter
        ));
    }
    for (i, &d) in rec.diag.iter().enumerate() {
        if !d.is_finite() {
            return Err(format!("non-finite diagnostic {i} in {path} at draw {k}"));
        }
    }
    for (which, sl) in [("time0", &rec.x), ("time n/2", &rec.y)] {
        for (i, &s) in sl.s.iter().enumerate() {
            if !s.is_finite() {
                return Err(format!("non-finite winding {i} ({which}) in {path} at draw {k}"));
            }
        }
        for (i, &v) in sl.v.iter().enumerate() {
            if !v.is_finite() {
                return Err(format!(
                    "non-finite block {i} ({which}) in {path} at draw {k}"
                ));
            }
            if (v as f64).abs() > 1.000001 {
                return Err(format!(
                    "block out of range in {path} at draw {k} ({which} index {i}): abs {} > 1.000001",
                    (v as f64).abs()
                ));
            }
        }
    }
    Ok(())
}

fn read_validated(z: &mut Zstd, k: u32, warm: u32, stride: u32) -> Res<Rec> {
    let mut buf = [0u8; RECORD_BYTES];
    let got = z.read_exact(&mut buf)?;
    if !got {
        return Err(format!(
            "truncated stream {}: expected another record at draw {k} (record length {RECORD_BYTES})",
            z.path
        ));
    }
    let rec = parse_record(&buf);
    validate_record(&z.path, k, &rec, warm, stride)?;
    Ok(rec)
}

fn check_no_extra(z: &mut Zstd) -> Res<()> {
    let mut b = [0u8; 1];
    if z.read_exact(&mut b)? {
        return Err(format!(
            "extra bytes after the registered records in {}",
            z.path
        ));
    }
    Ok(())
}

struct ChainIn {
    z: Zstd,
    warm: u32,
    stride: u32,
}

fn open_chain(dir: &Path, layout: Layout, stage: Stage, j: u32) -> Res<ChainIn> {
    let path = chain_path(dir, layout, stage, j);
    let mut z = Zstd::open(&path)?;
    let header = read_header_line(&mut z)?;
    let expect = expected_header(layout, stage, j);
    if header != expect {
        return Err(format!(
            "header mismatch for {}: found {header:?} expected {expect:?}",
            path.display()
        ));
    }
    Ok(ChainIn {
        z,
        warm: stage.warm,
        stride: stage.stride,
    })
}

// --- score ---------------------------------------------------------------

fn clip_z(s: f64, vs: f64) -> f64 {
    let r = s / vs;
    let c = if r > 2.0 {
        2.0
    } else if r < -2.0 {
        -2.0
    } else {
        r
    };
    c / 2.0
}

fn h_event(vx: &[f32; N3], vy: &[f32; N3], m: f64, u: f64) -> f64 {
    let mut sum = 0.0;
    for i in 0..N3 {
        let dx = vx[i] as f64 - m;
        let dy = vy[i] as f64 - m;
        sum += dx * dy;
    }
    let mean = sum / (N3 as f64);
    if mean > u { 1.0 } else { 0.0 }
}

fn f_score(zx: [f64; 3], zy: [f64; 3], h: f64, a: f64, b: f64) -> f64 {
    let mut dot = 0.0;
    for j in 0..3 {
        dot += zx[j] * zy[j];
    }
    a * dot / 3.0 + b * h
}

struct Scores {
    wj: f64,
    sj: f64,
    wc: f64,
    sc: f64,
    h_cross: f64,
}

fn weight_sinh(d: f64) -> (f64, f64) {
    ((-d).exp(), d.sinh())
}

/// Observation or product pair at one draw.
/// (x1, y1) and (x2, y2) are the two boundary pairs.
fn score_pair(x1: &Slice, y1: &Slice, x2: &Slice, y2: &Slice, g: Marginals) -> Scores {
    let zx1 = [clip_z(x1.s[0], g.vs), clip_z(x1.s[1], g.vs), clip_z(x1.s[2], g.vs)];
    let zy1 = [clip_z(y1.s[0], g.vs), clip_z(y1.s[1], g.vs), clip_z(y1.s[2], g.vs)];
    let zx2 = [clip_z(x2.s[0], g.vs), clip_z(x2.s[1], g.vs), clip_z(x2.s[2], g.vs)];
    let zy2 = [clip_z(y2.s[0], g.vs), clip_z(y2.s[1], g.vs), clip_z(y2.s[2], g.vs)];
    let h11 = h_event(&x1.v, &y1.v, g.m, g.u);
    let h22 = h_event(&x2.v, &y2.v, g.m, g.u);
    let h12 = h_event(&x1.v, &y2.v, g.m, g.u);
    let h21 = h_event(&x2.v, &y1.v, g.m, g.u);
    let d_of = |a: f64, b: f64| {
        let f11 = f_score(zx1, zy1, h11, a, b);
        let f22 = f_score(zx2, zy2, h22, a, b);
        let f12 = f_score(zx1, zy2, h12, a, b);
        let f21 = f_score(zx2, zy1, h21, a, b);
        0.5 * (f11 + f22 - f12 - f21)
    };
    let (wj, sj) = weight_sinh(d_of(A_COEF, B_COEF));
    let (wc, sc) = weight_sinh(d_of(A_COEF, 0.0));
    Scores {
        wj,
        sj,
        wc,
        sc,
        h_cross: 0.5 * (h12 + h21),
    }
}

// --- statistics ----------------------------------------------------------

struct Welford {
    n: u64,
    mean: f64,
    m2: f64,
}

impl Welford {
    fn new() -> Welford {
        Welford { n: 0, mean: 0.0, m2: 0.0 }
    }
    fn push(&mut self, x: f64) {
        self.n += 1;
        let d = x - self.mean;
        self.mean += d / self.n as f64;
        let d2 = x - self.mean;
        self.m2 += d * d2;
    }
    fn sample_se(&self) -> Res<f64> {
        if self.n < 2 {
            return Err(format!(
                "need at least 2 values for a sample standard error, found {}",
                self.n
            ));
        }
        let var = (self.m2.max(0.0)) / (self.n - 1) as f64;
        Ok((var / self.n as f64).sqrt())
    }
}

fn mean_of(xs: &[f64]) -> Res<f64> {
    if xs.is_empty() {
        return Err("empty mean".into());
    }
    let mut s = 0.0;
    for &x in xs {
        s += x;
    }
    Ok(s / xs.len() as f64)
}

fn sample_se_slice(xs: &[f64]) -> Res<f64> {
    let mut w = Welford::new();
    for &x in xs {
        w.push(x);
    }
    w.sample_se()
}

struct GlobalFold {
    pair_means: Vec<f64>,
    batch_b: Welford,
    batch_2b: Welford,
}

impl GlobalFold {
    fn new() -> GlobalFold {
        GlobalFold {
            pair_means: Vec::new(),
            batch_b: Welford::new(),
            batch_2b: Welford::new(),
        }
    }
}

struct OpenFold {
    sum: f64,
    n: u64,
    cur_b: f64,
    n_b: u32,
    cur_2: f64,
    n_2: u32,
}

impl OpenFold {
    fn new() -> OpenFold {
        OpenFold { sum: 0.0, n: 0, cur_b: 0.0, n_b: 0, cur_2: 0.0, n_2: 0 }
    }
    fn push(&mut self, x: f64, g: &mut GlobalFold, b: u32, b2: u32) {
        self.sum += x;
        self.n += 1;
        self.cur_b += x;
        self.n_b += 1;
        if self.n_b == b {
            g.batch_b.push(self.cur_b / b as f64);
            self.cur_b = 0.0;
            self.n_b = 0;
        }
        self.cur_2 += x;
        self.n_2 += 1;
        if self.n_2 == b2 {
            g.batch_2b.push(self.cur_2 / b2 as f64);
            self.cur_2 = 0.0;
            self.n_2 = 0;
        }
    }
    fn finish(&mut self, g: &mut GlobalFold) -> Res<()> {
        if self.n == 0 || self.n_b != 0 || self.n_2 != 0 {
            return Err(
                "incomplete batch at the end of a pair; draws must be divisible by 2B".into(),
            );
        }
        g.pair_means.push(self.sum / self.n as f64);
        self.sum = 0.0;
        self.n = 0;
        Ok(())
    }
}

struct FiveOpen {
    wj: OpenFold,
    sj: OpenFold,
    wc: OpenFold,
    sc: OpenFold,
    df: OpenFold,
}

impl FiveOpen {
    fn new() -> FiveOpen {
        FiveOpen {
            wj: OpenFold::new(),
            sj: OpenFold::new(),
            wc: OpenFold::new(),
            sc: OpenFold::new(),
            df: OpenFold::new(),
        }
    }
    fn push(&mut self, sc: &Scores, g: &mut FiveGlobal, b: u32, b2: u32) {
        self.wj.push(sc.wj, &mut g.wj, b, b2);
        self.sj.push(sc.sj, &mut g.sj, b, b2);
        self.wc.push(sc.wc, &mut g.wc, b, b2);
        self.sc.push(sc.sc, &mut g.sc, b, b2);
        self.df.push(sc.wj - sc.wc, &mut g.df, b, b2);
    }
    fn finish(&mut self, g: &mut FiveGlobal) -> Res<()> {
        self.wj.finish(&mut g.wj)?;
        self.sj.finish(&mut g.sj)?;
        self.wc.finish(&mut g.wc)?;
        self.sc.finish(&mut g.sc)?;
        self.df.finish(&mut g.df)?;
        Ok(())
    }
}

struct FiveGlobal {
    wj: GlobalFold,
    sj: GlobalFold,
    wc: GlobalFold,
    sc: GlobalFold,
    df: GlobalFold,
    h_sum: f64,
    h_n: u64,
}

impl FiveGlobal {
    fn new() -> FiveGlobal {
        FiveGlobal {
            wj: GlobalFold::new(),
            sj: GlobalFold::new(),
            wc: GlobalFold::new(),
            sc: GlobalFold::new(),
            df: GlobalFold::new(),
            h_sum: 0.0,
            h_n: 0,
        }
    }
    fn add_h(&mut self, h_cross: f64) {
        self.h_sum += h_cross;
        self.h_n += 1;
    }
}

struct Estimate {
    mean: f64,
    se: f64,
    se_pairs: f64,
    se_b: f64,
    se_2b: f64,
    n_pairs: u64,
    n_b: u64,
    n_2b: u64,
}

fn estimate_of(g: &GlobalFold) -> Res<Estimate> {
    let mean = mean_of(&g.pair_means)?;
    let se_pairs = sample_se_slice(&g.pair_means)?;
    let se_b = g.batch_b.sample_se()?;
    let se_2b = g.batch_2b.sample_se()?;
    let se = se_pairs.max(se_b).max(se_2b);
    Ok(Estimate {
        mean,
        se,
        se_pairs,
        se_b,
        se_2b,
        n_pairs: g.pair_means.len() as u64,
        n_b: g.batch_b.n,
        n_2b: g.batch_2b.n,
    })
}

struct Ensemble {
    wj: Estimate,
    sj: Estimate,
    wc: Estimate,
    sc: Estimate,
    df: Estimate,
    h: f64,
    pair_wj: Vec<f64>,
    pair_wc: Vec<f64>,
    /// Chain-averaged diagnostics per observation pair: temporal, block, spatial (raw).
    pair_diag: [Vec<f64>; 3],
}

fn finish_ensemble(g: FiveGlobal, diags: [Vec<f64>; 3]) -> Res<Ensemble> {
    if g.h_n == 0 {
        return Err("no draws in ensemble".into());
    }
    Ok(Ensemble {
        wj: estimate_of(&g.wj)?,
        sj: estimate_of(&g.sj)?,
        wc: estimate_of(&g.wc)?,
        sc: estimate_of(&g.sc)?,
        df: estimate_of(&g.df)?,
        h: g.h_sum / g.h_n as f64,
        pair_wj: g.wj.pair_means,
        pair_wc: g.wc.pair_means,
        pair_diag: diags,
    })
}

fn require_divisible(draws: u32, b: u32) -> Res<()> {
    if b == 0 {
        return Err("block size must be positive".into());
    }
    let b2 = b as u64 * 2;
    if b2 > draws as u64 {
        return Err(format!("2B = {b2} exceeds the series length {draws}"));
    }
    if draws as u64 % (b as u64) != 0 || draws as u64 % b2 != 0 {
        return Err(format!(
            "series length {draws} is not divisible by B = {b} and 2B = {b2}"
        ));
    }
    Ok(())
}

fn accum_diags(sum: &[[f64; 3]; 4], draws: u32, pair_a: usize, pair_b: usize, out: &mut [Vec<f64>; 3]) {
    let nd = draws as f64;
    for d in 0..3 {
        let ma = sum[pair_a][d] / nd;
        let mb = sum[pair_b][d] / nd;
        out[d].push(0.5 * (ma + mb));
    }
}

fn finish_chain(c: ChainIn) -> Res<()> {
    let mut z = c.z;
    check_no_extra(&mut z)?;
    z.finish()
}

fn read_production(
    dir: &Path,
    layout: Layout,
    stage: Stage,
    g: Marginals,
    block: u32,
) -> Res<(Ensemble, Ensemble)> {
    require_divisible(stage.draws, block)?;
    if stage.chains % 4 != 0 {
        return Err(format!("chain count {} is not a multiple of 4", stage.chains));
    }
    let b2 = block * 2;
    let mut obs = FiveGlobal::new();
    let mut prod = FiveGlobal::new();
    let mut diag_obs: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let quads = stage.chains / 4;
    for q in 0..quads {
        let mut c0 = open_chain(dir, layout, stage, 4 * q)?;
        let mut c1 = open_chain(dir, layout, stage, 4 * q + 1)?;
        let mut c2 = open_chain(dir, layout, stage, 4 * q + 2)?;
        let mut c3 = open_chain(dir, layout, stage, 4 * q + 3)?;
        let mut open_a = FiveOpen::new();
        let mut open_b = FiveOpen::new();
        let mut open_p = FiveOpen::new();
        let mut dsum = [[0.0; 3]; 4];
        for k in 0..stage.draws {
            let r0 = read_validated(&mut c0.z, k, c0.warm, c0.stride)?;
            let r1 = read_validated(&mut c1.z, k, c1.warm, c1.stride)?;
            let r2 = read_validated(&mut c2.z, k, c2.warm, c2.stride)?;
            let r3 = read_validated(&mut c3.z, k, c3.warm, c3.stride)?;
            let rs = [&r0, &r1, &r2, &r3];
            for c in 0..4 {
                for i in 0..3 {
                    dsum[c][i] += rs[c].diag[i];
                }
            }
            let s_a = score_pair(&r0.x, &r0.y, &r1.x, &r1.y, g);
            let s_b = score_pair(&r2.x, &r2.y, &r3.x, &r3.y, g);
            let s_p = score_pair(&r0.x, &r1.y, &r2.x, &r3.y, g);
            open_a.push(&s_a, &mut obs, block, b2);
            open_b.push(&s_b, &mut obs, block, b2);
            open_p.push(&s_p, &mut prod, block, b2);
            obs.add_h(s_a.h_cross);
            obs.add_h(s_b.h_cross);
            prod.add_h(s_p.h_cross);
        }
        open_a.finish(&mut obs)?;
        open_b.finish(&mut obs)?;
        open_p.finish(&mut prod)?;
        accum_diags(&dsum, stage.draws, 0, 1, &mut diag_obs);
        accum_diags(&dsum, stage.draws, 2, 3, &mut diag_obs);
        finish_chain(c0)?;
        finish_chain(c1)?;
        finish_chain(c2)?;
        finish_chain(c3)?;
    }
    let obs_e = finish_ensemble(obs, diag_obs)?;
    let prod_e = finish_ensemble(prod, [Vec::new(), Vec::new(), Vec::new()])?;
    Ok((obs_e, prod_e))
}

fn read_haar(dir: &Path, layout: Layout, stage: Stage, g: Marginals, block: u32) -> Res<Ensemble> {
    require_divisible(stage.draws, block)?;
    if stage.chains % 2 != 0 {
        return Err(format!("chain count {} is not even", stage.chains));
    }
    let b2 = block * 2;
    let mut obs = FiveGlobal::new();
    let mut diag_obs: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let pairs = stage.chains / 2;
    for p in 0..pairs {
        let mut c0 = open_chain(dir, layout, stage, 2 * p)?;
        let mut c1 = open_chain(dir, layout, stage, 2 * p + 1)?;
        let mut open = FiveOpen::new();
        let mut dsum = [[0.0; 3]; 2];
        for k in 0..stage.draws {
            let r0 = read_validated(&mut c0.z, k, c0.warm, c0.stride)?;
            let r1 = read_validated(&mut c1.z, k, c1.warm, c1.stride)?;
            for i in 0..3 {
                dsum[0][i] += r0.diag[i];
                dsum[1][i] += r1.diag[i];
            }
            let s = score_pair(&r0.x, &r0.y, &r1.x, &r1.y, g);
            open.push(&s, &mut obs, block, b2);
            obs.add_h(s.h_cross);
        }
        open.finish(&mut obs)?;
        let nd = stage.draws as f64;
        for d in 0..3 {
            diag_obs[d].push(0.5 * (dsum[0][d] / nd + dsum[1][d] / nd));
        }
        finish_chain(c0)?;
        finish_chain(c1)?;
    }
    finish_ensemble(obs, diag_obs)
}

// --- autocorrelation -----------------------------------------------------

#[derive(Clone, Copy)]
enum Tau {
    Constant,
    Censored,
    Closed(f64),
}

fn series_mean(x: &[f64]) -> f64 {
    // Shift by x[0] so a run of equal values centers exactly when the
    // repeated addition would otherwise drift.
    let shift = x[0];
    let mut acc = 0.0;
    for &v in x {
        acc += v - shift;
    }
    shift + acc / x.len() as f64
}

fn integrated_tau(x: &[f64]) -> Res<Tau> {
    let n = x.len();
    if n <= LAG_CAP {
        return Err(format!(
            "series length {n} is too short for the {LAG_CAP}-lag window"
        ));
    }
    if x.iter().all(|&v| v == x[0]) {
        // Exact arithmetic gives C(0) = 0. Repeated addition of a non-dyadic
        // constant need not round back to that constant, so identity is the check.
        return Ok(Tau::Constant);
    }
    let mean = series_mean(x);
    let mut c = vec![0.0; LAG_CAP + 1];
    for lag in 0..=LAG_CAP {
        let mut s = 0.0;
        for i in 0..(n - lag) {
            s += (x[i] - mean) * (x[i + lag] - mean);
        }
        c[lag] = s / n as f64;
    }
    if c[0] == 0.0 {
        return Ok(Tau::Constant);
    }
    let mut tau = 0.5;
    for k in 1..=(LAG_CAP / 2) {
        let gamma = (c[2 * k - 1] + c[2 * k]) / c[0];
        if !gamma.is_finite() {
            return Err("non-finite autocorrelation gamma".into());
        }
        if gamma <= 0.0 {
            return Ok(Tau::Closed(tau));
        }
        tau += gamma;
    }
    Ok(Tau::Censored)
}

fn least_pow2_at_least(need: f64) -> Res<u32> {
    if !(need.is_finite() && need > 0.0) {
        return Err(format!("cannot form a block size from {need}"));
    }
    let mut b: u32 = 1;
    while (b as f64) < need {
        if b > (1 << 30) {
            return Err("block size overflowed while rounding up to a power of two".into());
        }
        b *= 2;
    }
    Ok(b)
}

struct TauRow {
    name: String,
    tau: Tau,
    joint: bool,
}

fn run_pilot(dir: &Path, layout: Layout) -> Res<()> {
    let stage = stage3();
    if stage.chains != 8 {
        return Err("pilot expects 8 chains".into());
    }
    let mut rows: Vec<TauRow> = Vec::new();
    let pairs = stage.chains / 2;
    for p in 0..pairs {
        let mut c0 = open_chain(dir, layout, stage, 2 * p)?;
        let mut c1 = open_chain(dir, layout, stage, 2 * p + 1)?;
        let n = stage.draws as usize;
        let mut wj = Vec::with_capacity(n);
        let mut wc = Vec::with_capacity(n);
        let mut d0 = [Vec::new(), Vec::new(), Vec::new()];
        let mut d1 = [Vec::new(), Vec::new(), Vec::new()];
        for s in d0.iter_mut().chain(d1.iter_mut()) {
            s.reserve(n);
        }
        for k in 0..stage.draws {
            let r0 = read_validated(&mut c0.z, k, c0.warm, c0.stride)?;
            let r1 = read_validated(&mut c1.z, k, c1.warm, c1.stride)?;
            let sc = score_pair(&r0.x, &r0.y, &r1.x, &r1.y, INTER);
            wj.push(sc.wj);
            wc.push(sc.wc);
            for i in 0..3 {
                d0[i].push(r0.diag[i]);
                d1[i].push(r1.diag[i]);
            }
        }
        finish_chain(c0)?;
        finish_chain(c1)?;
        rows.push(TauRow {
            name: format!("joint_p{p}"),
            tau: integrated_tau(&wj)?,
            joint: true,
        });
        rows.push(TauRow {
            name: format!("comp_p{p}"),
            tau: integrated_tau(&wc)?,
            joint: false,
        });
        let names = ["temporal", "block", "spatial"];
        for (chain, series) in [(2 * p, &d0), (2 * p + 1, &d1)] {
            for i in 0..3 {
                rows.push(TauRow {
                    name: format!("diag_c{chain}_{}", names[i]),
                    tau: integrated_tau(&series[i])?,
                    joint: false,
                });
            }
        }
    }

    println!("pilot_series = {}", rows.len());
    let mut n_const = 0u32;
    let mut n_cens = 0u32;
    let mut n_closed = 0u32;
    let mut any_joint_nonconst = false;
    let mut max_tau: Option<f64> = None;
    for r in &rows {
        match r.tau {
            Tau::Constant => {
                n_const += 1;
                println!("series {} constant", r.name);
            }
            Tau::Censored => {
                n_cens += 1;
                if r.joint {
                    any_joint_nonconst = true;
                }
                println!("series {} censored", r.name);
            }
            Tau::Closed(t) => {
                n_closed += 1;
                if r.joint {
                    any_joint_nonconst = true;
                }
                max_tau = Some(match max_tau {
                    Some(m) => m.max(t),
                    None => t,
                });
                println!("series {} tau={}", r.name, fmt(t));
            }
        }
    }
    println!("pilot_constant = {n_const}");
    println!("pilot_censored = {n_cens}");
    println!("pilot_closed = {n_closed}");
    match max_tau {
        Some(t) => println!("max_tau = {}", fmt(t)),
        None => println!("max_tau = none"),
    }
    // B from the closed series only. With no closed series the floor is 4 when
    // nothing was censored (every series constant); otherwise B is undefined.
    let b = if let Some(t) = max_tau {
        Some(least_pow2_at_least((8.0 * t).max(4.0))?)
    } else if n_cens == 0 {
        Some(4u32)
    } else {
        None
    };
    let eligible = any_joint_nonconst && n_cens == 0 && matches!(b, Some(bb) if bb <= 64);
    let b_txt = match b {
        Some(bb) => bb.to_string(),
        None => "NA".to_string(),
    };
    let flag = if eligible { "ELIGIBLE" } else { "NOT ELIGIBLE" };
    println!("B = {b_txt} {flag}");
    Ok(())
}

// --- gates and decision --------------------------------------------------

fn fmt(x: f64) -> String {
    let y = if x == 0.0 { 0.0 } else { x };
    format!("{y:.16e}")
}

fn print_est(label: &str, e: &Estimate) {
    println!(
        "{label} mean={} SE={} se_pairs={} se_B={} se_2B={} n_pairs={} n_batch_B={} n_batch_2B={}",
        fmt(e.mean),
        fmt(e.se),
        fmt(e.se_pairs),
        fmt(e.se_b),
        fmt(e.se_2b),
        e.n_pairs,
        e.n_b,
        e.n_2b
    );
}

struct Gate {
    name: String,
    pass: bool,
    detail: String,
}

fn gate_s(name: &str, e: &Estimate) -> Gate {
    let limit = 0.008_f64.max(Z_CRIT * e.se);
    let abs = e.mean.abs();
    let pass = e.mean.is_finite() && e.se.is_finite() && abs <= limit;
    Gate {
        name: name.into(),
        pass,
        detail: format!(
            "abs={} se={} limit={}",
            fmt(abs),
            fmt(e.se),
            fmt(limit)
        ),
    }
}

fn gate_w(name: &str, e: &Estimate) -> Gate {
    let upper = e.mean + Z_CRIT * e.se;
    let pass = e.mean.is_finite() && e.se.is_finite() && upper >= 1.0;
    Gate {
        name: name.into(),
        pass,
        detail: format!(
            "mean={} se={} mean_plus_3.8se={}",
            fmt(e.mean),
            fmt(e.se),
            fmt(upper)
        ),
    }
}

fn gate_h(name: &str, prev: f64) -> Gate {
    let pass = prev.is_finite() && prev >= 0.30 && prev <= 0.70;
    Gate {
        name: name.into(),
        pass,
        detail: format!("prevalence={}", fmt(prev)),
    }
}

fn gate_hot_cold(name: &str, values: &[f64], floor: f64) -> Res<Gate> {
    if values.len() % 2 != 0 || values.is_empty() {
        return Err(format!("{name}: expected an even positive number of pairs"));
    }
    let mut hot = Vec::new();
    let mut cold = Vec::new();
    for (p, &v) in values.iter().enumerate() {
        if p % 2 == 0 {
            hot.push(v);
        } else {
            cold.push(v);
        }
    }
    let mh = mean_of(&hot)?;
    let mc = mean_of(&cold)?;
    let se_h = sample_se_slice(&hot)?;
    let se_c = sample_se_slice(&cold)?;
    let diff = (mh - mc).abs();
    let scale = Z_CRIT * (se_h * se_h + se_c * se_c).sqrt();
    let limit = floor.max(scale);
    let pass = diff.is_finite() && limit.is_finite() && diff <= limit;
    Ok(Gate {
        name: name.into(),
        pass,
        detail: format!(
            "hot={} cold={} abs_diff={} se_hot={} se_cold={} floor={} limit={}",
            fmt(mh),
            fmt(mc),
            fmt(diff),
            fmt(se_h),
            fmt(se_c),
            fmt(floor),
            fmt(limit)
        ),
    })
}

fn gate_precision(e: &Estimate) -> Gate {
    let half = Z_CRIT * e.se;
    let pass = e.se.is_finite() && e.se > 0.0 && half <= 0.006;
    Gate {
        name: "precision".into(),
        pass,
        detail: format!("se={} half_width={}", fmt(e.se), fmt(half)),
    }
}

fn classify(gates_ok: bool, mean: f64, se: f64, threshold: f64) -> &'static str {
    if !gates_ok {
        return "INCONCLUSIVE (gates)";
    }
    let half = Z_CRIT * se;
    let lo = mean - half;
    let hi = mean + half;
    if hi < threshold {
        "EXCLUDES"
    } else if lo > threshold {
        "ABOVE"
    } else {
        "INCONCLUSIVE (interval overlaps)"
    }
}

fn run_full(dir: &Path, layout: Layout, b: u32) -> Res<()> {
    println!("--- full ---");
    println!("block_argument = {b}");
    let haar_stage = stage4();
    let prod_stage = stage5(layout, b);
    println!(
        "haar_chains = {} haar_draws = {} haar_block = 8",
        haar_stage.chains, haar_stage.draws
    );
    println!(
        "production_chains = {} production_draws = {} production_warm = {} production_block = {b}",
        prod_stage.chains, prod_stage.draws, prod_stage.warm
    );
    require_divisible(haar_stage.draws, 8)?;
    require_divisible(prod_stage.draws, b)?;

    let haar = read_haar(dir, layout, haar_stage, HAAR, 8)?;
    let (prod, product) = read_production(dir, layout, prod_stage, INTER, b)?;
    // Headers, record counts, update counters, finiteness and block bounds are
    // enforced while the streams are read. Both ensembles are in hand.
    println!("gate records header_counters_finite_blocks PASS");

    let mut gates = Vec::new();
    gates.push(gate_s("haar joint_S", &haar.sj));
    gates.push(gate_w("haar joint_W", &haar.wj));
    gates.push(gate_s("haar comp_S", &haar.sc));
    gates.push(gate_w("haar comp_W", &haar.wc));
    gates.push(gate_h("haar crossed_H", haar.h));
    gates.push(gate_s("product joint_S", &product.sj));
    gates.push(gate_w("product joint_W", &product.wj));
    gates.push(gate_s("product comp_S", &product.sc));
    gates.push(gate_w("product comp_W", &product.wc));
    gates.push(gate_h("product crossed_H", product.h));
    gates.push(gate_hot_cold("hot_cold joint_W", &prod.pair_wj, 0.008)?);
    gates.push(gate_hot_cold("hot_cold comp_W", &prod.pair_wc, 0.008)?);
    gates.push(gate_hot_cold("hot_cold temporal", &prod.pair_diag[0], 0.015)?);
    gates.push(gate_hot_cold("hot_cold block", &prod.pair_diag[1], 0.002)?);
    let spatial: Vec<f64> = prod.pair_diag[2].iter().map(|v| v / INTER.vs).collect();
    gates.push(gate_hot_cold("hot_cold spatial", &spatial, 0.05)?);
    gates.push(gate_precision(&prod.wj));

    print_est("haar joint_W", &haar.wj);
    print_est("haar joint_S", &haar.sj);
    print_est("haar comp_W", &haar.wc);
    print_est("haar comp_S", &haar.sc);
    println!("haar crossed_H prevalence={}", fmt(haar.h));
    print_est("product joint_W", &product.wj);
    print_est("product joint_S", &product.sj);
    print_est("product comp_W", &product.wc);
    print_est("product comp_S", &product.sc);
    println!("product crossed_H prevalence={}", fmt(product.h));
    print_est("production joint_W", &prod.wj);
    print_est("production comp_W", &prod.wc);
    print_est("production joint_S", &prod.sj);
    print_est("production paired_difference", &prod.df);

    let mut all_ok = true;
    for g in &gates {
        let flag = if g.pass { "PASS" } else { "FAIL" };
        if !g.pass {
            all_ok = false;
        }
        println!("gate {} {} {}", g.name, g.detail, flag);
    }
    println!("gates_passed = {}", if all_ok { "yes" } else { "no" });

    let (jlo, jhi) = {
        let half = Z_CRIT * prod.wj.se;
        (prod.wj.mean - half, prod.wj.mean + half)
    };
    let (clo, chi) = {
        let half = Z_CRIT * prod.wc.se;
        (prod.wc.mean - half, prod.wc.mean + half)
    };
    let (dlo, dhi) = {
        let half = Z_CRIT * prod.df.se;
        (prod.df.mean - half, prod.df.mean + half)
    };
    let t45 = (-1.0 / T45_DEN).exp();
    let t80 = (-1.0 / T80_DEN).exp();
    println!(
        "joint W mean={} SE={} interval = mean ± 3.8 SE = [{}, {}]",
        fmt(prod.wj.mean),
        fmt(prod.wj.se),
        fmt(jlo),
        fmt(jhi)
    );
    println!(
        "comparator W mean={} SE={} interval = mean ± 3.8 SE = [{}, {}] descriptive",
        fmt(prod.wc.mean),
        fmt(prod.wc.se),
        fmt(clo),
        fmt(chi)
    );
    println!(
        "paired difference mean={} SE={} interval = mean ± 3.8 SE = [{}, {}] descriptive",
        fmt(prod.df.mean),
        fmt(prod.df.se),
        fmt(dlo),
        fmt(dhi)
    );
    println!("threshold_1/45 = {}", fmt(t45));
    println!("threshold_1/80 = {}", fmt(t80));
    let c45 = classify(all_ok, prod.wj.mean, prod.wj.se, t45);
    let c80 = classify(all_ok, prod.wj.mean, prod.wj.se, t80);
    println!("classification: primary 1/45: {c45}; descriptive 1/80: {c80}");
    Ok(())
}
