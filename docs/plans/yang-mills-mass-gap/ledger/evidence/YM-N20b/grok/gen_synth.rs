//! Synthetic N20 / N20b streams for the reducer tests.
//! Usage: gen_synth DIR SCENARIO
//!
//! Scenarios write only under DIR. n20-* uses two-digit chain names and the
//! N20 seed formula. The other scenarios use the N20b pilot layout.

use std::env;
use std::fs::{self, File};
use std::io::{Write, BufWriter};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

const N3: usize = 216;
const M_C1: f64 = 8.95884617689902130e-1;
const U_C1: f64 = -6.61476627962111564e-6;
const VS_C1: f64 = 1.88246527048978614e1;
const M_C0: f64 = 5.29357776289425930e-1;
const U_C0: f64 = -3.60954057097145056e-6;
const VS_C0: f64 = 9.24938255707963819e0;
const DEV: f64 = 0.05;

#[derive(Clone, Copy)]
struct Layout {
    digits: usize,
    n20: bool,
}

const LAY_N20: Layout = Layout { digits: 2, n20: true };
const LAY_N20B: Layout = Layout { digits: 3, n20: false };

#[derive(Clone, Copy)]
struct Stage {
    s: u32,
    c: u32,
    chains: u32,
    warm: u32,
    draws: u32,
    stride: u32,
}

fn seed_of(lay: Layout, c: u32, s: u32, j: u32) -> u64 {
    if lay.n20 {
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

fn header(lay: Layout, st: Stage, j: u32) -> String {
    format!(
        "N20v1 n=6 beta={} seed={} start={} warm={} draws={} stride={}\n",
        beta_of(st.c),
        seed_of(lay, st.c, st.s, j),
        start_of(j),
        st.warm,
        st.draws,
        st.stride
    )
}

fn chain_name(lay: Layout, st: Stage, j: u32) -> String {
    if lay.digits == 3 {
        format!("s{}-n6-c{}-j{j:03}.zst", st.s, st.c)
    } else {
        format!("s{}-n6-c{}-j{j:02}.zst", st.s, st.c)
    }
}

fn level(m: f64, sign: f64) -> f32 {
    (m + sign * DEV) as f32
}

fn h_mean(vx: f32, vy: f32, m: f64) -> f64 {
    let dx = vx as f64 - m;
    let dy = vy as f64 - m;
    // Every block on a slice is equal, so the mean product is the product.
    let _ = N3;
    dx * dy
}

fn h_flag(vx: f32, vy: f32, m: f64, u: f64) -> f64 {
    if h_mean(vx, vy, m) > u { 1.0 } else { 0.0 }
}

fn assert_patterns() {
    for (name, m, u) in [("interacting", M_C1, U_C1), ("Haar", M_C0, U_C0)] {
        let p = level(m, 1.0);
        let n = level(m, -1.0);
        assert!(
            (p as f64).abs() <= 1.000001 && (n as f64).abs() <= 1.000001,
            "{name} block level out of range: {p} {n}"
        );
        assert!(p != n, "{name} levels collapsed");
        let hpp = h_flag(p, p, m, u);
        let hnn = h_flag(n, n, m, u);
        let hpn = h_flag(p, n, m, u);
        let hnp = h_flag(n, p, m, u);
        assert!(
            hpp == 1.0 && hnn == 1.0 && hpn == 0.0 && hnp == 0.0,
            "{name} H pattern failed: PP={hpp} NN={hnn} PN={hpn} NP={hnp} products PP={} PN={}",
            h_mean(p, p, m),
            h_mean(p, n, m)
        );
    }
}

fn z_of(s: f64, vs: f64) -> f64 {
    let r = s / vs;
    let c = if r > 2.0 { 2.0 } else if r < -2.0 { -2.0 } else { r };
    c / 2.0
}

#[derive(Clone, Copy)]
enum Fill {
    /// Even draws: every slice high. Odd draws: first chain high, second chain low on both slices.
    /// Windings zero. Joint W alternates between 1 and exp(-1/8).
    PilotAlt,
    /// Block signs that cancel the event contribution to D. Windings zero.
    NullCancel,
    /// NullCancel blocks plus a per-pair winding signal. `hi` is the requested Y clip.
    /// High when floor(p/2) is even, so hot and cold groups are balanced.
    Signal { hi: f64, lo: f64 },
    /// Same blocks, but every hot pair uses `hot` and every cold pair uses `cold`.
    HotCold { hot: f64, cold: f64 },
    /// Everything constant and matched, so every weight series is constant.
    Constant,
    /// PilotAlt, except the temporal diagnostic is the draw index (long correlation).
    Censored,
    /// Blocks sit on the absolute-value boundary ±1.
    Edge,
}

#[derive(Clone, Copy)]
struct Built {
    counter_mode: CounterMode,
    corrupt: Corrupt,
}

#[derive(Clone, Copy)]
enum CounterMode {
    Registered,
    Zero,
}

#[derive(Clone, Copy)]
enum Corrupt {
    None,
    NanDiag,
    InfWind,
    Block(f32),
    Truncate(u32),
    ExtraByte,
    BadHeader,
}

fn push_u32(buf: &mut Vec<u8>, v: u32) {
    buf.extend_from_slice(&v.to_le_bytes());
}
fn push_f64(buf: &mut Vec<u8>, v: f64) {
    buf.extend_from_slice(&v.to_le_bytes());
}
fn push_f32(buf: &mut Vec<u8>, v: f32) {
    buf.extend_from_slice(&v.to_le_bytes());
}

struct SliceSpec {
    s: [f64; 3],
    v: f32,
}

fn slice_of(fill: Fill, j: u32, k: u32, which_y: bool, m: f64, vs: f64) -> SliceSpec {
    let first = j % 2 == 0;
    let odd = k % 2 == 1;
    let (vx, vy, windings) = match fill {
        Fill::PilotAlt | Fill::Censored => {
            let v = if !odd {
                level(m, 1.0)
            } else if first {
                level(m, 1.0)
            } else {
                level(m, -1.0)
            };
            (v, v, [0.0; 3])
        }
        Fill::NullCancel | Fill::Signal { .. } | Fill::HotCold { .. } => {
            // Type 1 (even k): first X=Y=P, second X=N Y=P.
            // Type 2 (odd k): first X=N Y=P, second X=Y=P.
            let (x, y) = if !odd {
                if first {
                    (level(m, 1.0), level(m, 1.0))
                } else {
                    (level(m, -1.0), level(m, 1.0))
                }
            } else if first {
                (level(m, -1.0), level(m, 1.0))
            } else {
                (level(m, 1.0), level(m, 1.0))
            };
            let delta = match fill {
                Fill::Signal { hi, lo } => {
                    let p = j / 2;
                    if (p / 2) % 2 == 0 { hi } else { lo }
                }
                Fill::HotCold { hot, cold } => {
                    let p = j / 2;
                    if p % 2 == 0 { hot } else { cold }
                }
                _ => 0.0,
            };
            let s = if delta == 0.0 && !matches!(fill, Fill::Signal { .. } | Fill::HotCold { .. }) {
                [0.0; 3]
            } else if matches!(fill, Fill::NullCancel) {
                [0.0; 3]
            } else {
                let zx = if first { 1.0 } else { -1.0 };
                let zy = if first { delta } else { -delta };
                // s = 2 z vs recovers z when |2z| <= 2.
                let z = if which_y { zy } else { zx };
                let s = 2.0 * z * vs;
                [s, s, s]
            };
            (x, y, s)
        }
        Fill::Constant => (level(m, 1.0), level(m, 1.0), [0.0; 3]),
        Fill::Edge => (1.0, -1.0, [0.0; 3]),
    };
    let v = if which_y { vy } else { vx };
    SliceSpec { s: windings, v }
}

fn write_chain(
    dir: &Path,
    lay: Layout,
    st: Stage,
    j: u32,
    fill: Fill,
    built: Built,
) -> std::io::Result<()> {
    let m = if st.c == 0 { M_C0 } else { M_C1 };
    let vs = if st.c == 0 { VS_C0 } else { VS_C1 };
    let mut raw = Vec::new();
    let mut head = header(lay, st, j);
    if matches!(built.corrupt, Corrupt::BadHeader) {
        head = head.replace("beta=2.3898", "beta=2.4734");
    }
    raw.extend_from_slice(head.as_bytes());
    let nrec = match built.corrupt {
        Corrupt::Truncate(n) => n,
        Corrupt::BadHeader => 0,
        _ => st.draws,
    };
    for k in 0..nrec {
        let counter = match built.counter_mode {
            CounterMode::Registered => st.warm + (k + 1) * st.stride,
            CounterMode::Zero => 0,
        };
        push_u32(&mut raw, counter);
        let d0 = if matches!(fill, Fill::Censored) {
            k as f64
        } else {
            0.5
        };
        let d0 = if matches!(built.corrupt, Corrupt::NanDiag) && k == 0 {
            f64::NAN
        } else {
            d0
        };
        push_f64(&mut raw, d0);
        push_f64(&mut raw, 0.25);
        push_f64(&mut raw, 0.125);
        for which_y in [false, true] {
            let mut sl = slice_of(fill, j, k, which_y, m, vs);
            if matches!(built.corrupt, Corrupt::InfWind) && k == 0 && !which_y {
                sl.s[0] = f64::INFINITY;
            }
            for s in sl.s {
                push_f64(&mut raw, s);
            }
            for i in 0..N3 {
                let mut v = sl.v;
                if let Corrupt::Block(b) = built.corrupt {
                    if k == 0 && !which_y && i == 0 {
                        v = b;
                    }
                }
                push_f32(&mut raw, v);
            }
        }
    }
    if matches!(built.corrupt, Corrupt::ExtraByte) {
        raw.push(0xff);
    }
    let path = dir.join(chain_name(lay, st, j));
    compress_to(&path, &raw)
}

fn compress_to(path: &Path, raw: &[u8]) -> std::io::Result<()> {
    let mut child = Command::new("zstd")
        .args(["-1", "-c"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()?;
    {
        let mut sin = child.stdin.take().unwrap();
        sin.write_all(raw)?;
    }
    let out = child.wait_with_output()?;
    if !out.status.success() {
        return Err(std::io::Error::other("zstd compress failed"));
    }
    let mut f = File::create(path)?;
    f.write_all(&out.stdout)?;
    Ok(())
}

fn write_stage(dir: &Path, lay: Layout, st: Stage, fill: Fill, built: Built) -> std::io::Result<()> {
    for j in 0..st.chains {
        write_chain(dir, lay, st, j, fill, built)?;
    }
    Ok(())
}

fn stage3() -> Stage {
    Stage { s: 3, c: 1, chains: 8, warm: 4096, draws: 1024, stride: 8 }
}
fn stage4() -> Stage {
    Stage { s: 4, c: 0, chains: 16, warm: 2, draws: 256, stride: 1 }
}
fn stage5_n20() -> Stage {
    Stage { s: 5, c: 1, chains: 32, warm: 4096, draws: 1024, stride: 8 }
}

fn write_expected(dir: &Path, hi: f64, lo: f64) -> std::io::Result<()> {
    let z_hi = z_of(2.0 * hi * VS_C1, VS_C1);
    let z_lo = z_of(2.0 * lo * VS_C1, VS_C1);
    let d_of = |z: f64| 0.75 * 2.0 * (2.0 * z);
    let w_hi = (-d_of(z_hi)).exp();
    let w_lo = (-d_of(z_lo)).exp();
    let mean = 0.5 * (w_hi + w_lo);
    let se = (w_hi - w_lo).abs() / (2.0 * 15.0_f64.sqrt());
    let mut f = BufWriter::new(File::create(dir.join("EXPECTED.txt"))?);
    writeln!(f, "z_hi {z_hi:.17e}")?;
    writeln!(f, "z_lo {z_lo:.17e}")?;
    writeln!(f, "w_hi {w_hi:.17e}")?;
    writeln!(f, "w_lo {w_lo:.17e}")?;
    writeln!(f, "mean {mean:.17e}")?;
    writeln!(f, "se {se:.17e}")?;
    writeln!(f, "delta_hi {hi:.17e}")?;
    writeln!(f, "delta_lo {lo:.17e}")?;
    Ok(())
}

fn good() -> Built {
    Built { counter_mode: CounterMode::Registered, corrupt: Corrupt::None }
}

fn main() -> std::io::Result<()> {
    assert_patterns();
    let mut args = env::args().skip(1);
    let dir = PathBuf::from(args.next().expect("DIR"));
    let scenario = args.next().expect("SCENARIO");
    fs::create_dir_all(&dir)?;
    match scenario.as_str() {
        "n20-excludes" => {
            write_stage(&dir, LAY_N20, stage3(), Fill::PilotAlt, good())?;
            write_stage(&dir, LAY_N20, stage4(), Fill::NullCancel, good())?;
            write_stage(&dir, LAY_N20, stage5_n20(), Fill::Signal { hi: 0.016, lo: 0.018 }, good())?;
            write_expected(&dir, 0.016, 0.018)?;
        }
        "n20-mixed" => {
            write_stage(&dir, LAY_N20, stage3(), Fill::PilotAlt, good())?;
            write_stage(&dir, LAY_N20, stage4(), Fill::NullCancel, good())?;
            write_stage(&dir, LAY_N20, stage5_n20(), Fill::Signal { hi: 0.006, lo: 0.009 }, good())?;
            write_expected(&dir, 0.006, 0.009)?;
        }
        "n20-above" => {
            write_stage(&dir, LAY_N20, stage3(), Fill::PilotAlt, good())?;
            write_stage(&dir, LAY_N20, stage4(), Fill::NullCancel, good())?;
            write_stage(&dir, LAY_N20, stage5_n20(), Fill::Signal { hi: 0.001, lo: 0.0015 }, good())?;
            write_expected(&dir, 0.001, 0.0015)?;
        }
        "n20-null" => {
            write_stage(&dir, LAY_N20, stage3(), Fill::PilotAlt, good())?;
            write_stage(&dir, LAY_N20, stage4(), Fill::NullCancel, good())?;
            write_stage(&dir, LAY_N20, stage5_n20(), Fill::NullCancel, good())?;
        }
        "n20-hot" => {
            write_stage(&dir, LAY_N20, stage3(), Fill::PilotAlt, good())?;
            write_stage(&dir, LAY_N20, stage4(), Fill::NullCancel, good())?;
            write_stage(&dir, LAY_N20, stage5_n20(), Fill::HotCold { hot: 0.0, cold: 0.05 }, good())?;
        }
        "pilot-const" => {
            write_stage(&dir, LAY_N20B, stage3(), Fill::Constant, good())?;
        }
        "pilot-censored" => {
            write_stage(&dir, LAY_N20B, stage3(), Fill::Censored, good())?;
        }
        "edge-ok" => {
            write_stage(&dir, LAY_N20B, stage3(), Fill::Edge, good())?;
        }
        "bad-header" => {
            write_chain(&dir, LAY_N20B, stage3(), 0, Fill::Constant, Built {
                counter_mode: CounterMode::Registered,
                corrupt: Corrupt::BadHeader,
            })?;
        }
        "bad-counter" => {
            write_chain(&dir, LAY_N20B, stage3(), 0, Fill::Constant, Built {
                counter_mode: CounterMode::Zero,
                corrupt: Corrupt::None,
            })?;
            write_chain(&dir, LAY_N20B, stage3(), 1, Fill::Constant, good())?;
        }
        "bad-block" => {
            write_chain(&dir, LAY_N20B, stage3(), 0, Fill::Constant, Built {
                counter_mode: CounterMode::Registered,
                corrupt: Corrupt::Block(2.0),
            })?;
            write_chain(&dir, LAY_N20B, stage3(), 1, Fill::Constant, good())?;
        }
        "bad-nan" => {
            write_chain(&dir, LAY_N20B, stage3(), 0, Fill::Constant, Built {
                counter_mode: CounterMode::Registered,
                corrupt: Corrupt::NanDiag,
            })?;
            write_chain(&dir, LAY_N20B, stage3(), 1, Fill::Constant, good())?;
        }
        "bad-inf" => {
            write_chain(&dir, LAY_N20B, stage3(), 0, Fill::Constant, Built {
                counter_mode: CounterMode::Registered,
                corrupt: Corrupt::InfWind,
            })?;
            write_chain(&dir, LAY_N20B, stage3(), 1, Fill::Constant, good())?;
        }
        "bad-trunc" => {
            let built = Built { counter_mode: CounterMode::Registered, corrupt: Corrupt::Truncate(10) };
            write_chain(&dir, LAY_N20B, stage3(), 0, Fill::Constant, built)?;
            write_chain(&dir, LAY_N20B, stage3(), 1, Fill::Constant, built)?;
        }
        "bad-extra" => {
            write_chain(&dir, LAY_N20B, stage3(), 0, Fill::Constant, Built {
                counter_mode: CounterMode::Registered,
                corrupt: Corrupt::ExtraByte,
            })?;
            write_chain(&dir, LAY_N20B, stage3(), 1, Fill::Constant, good())?;
        }
        other => {
            eprintln!("unknown scenario {other}");
            std::process::exit(2);
        }
    }
    Ok(())
}
