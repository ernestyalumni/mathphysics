// YM-N21 independent reducer (Rust 2021, std only).
// Usage: reducer reduce RAW_DIR
use std::env;
use std::ffi::{OsStr, OsString};
use std::path::Path;
use std::process::{Command, Stdio};

const N: usize = 6;
const NB: usize = 216; // n^3 blocks per slice
const SL: usize = 24 + 4 * NB; // bytes per slice
const REC: usize = 28 + 2 * SL; // 76 + 8 n^3 = 1804
const K: f64 = 3.8;

#[derive(Clone, Copy)]
struct Par {
    c: u64,
    beta: &'static str,
    m: f64,
    u: f64,
    vs: f64,
}
const P0: Par = Par {
    c: 0,
    beta: "0",
    m: 5.29357776289425930e-1,
    u: -3.60954057097145056e-6,
    vs: 9.24938255707963819e0,
};
const P1: Par = Par {
    c: 1,
    beta: "2.3898",
    m: 8.95884617689902130e-1,
    u: -6.61476627962111564e-6,
    vs: 1.88246527048978614e1,
};
const DN: [&str; 3] = [
    "abs_temporal_line",
    "mean_block",
    "mean_abs_spatial_winding",
];

struct Stream {
    m: usize,
    z: Vec<[f64; 3]>,
    cv: Vec<f64>,
    diag: Vec<[f64; 3]>,
}

fn seed(c: u64, s: u64, j: u64) -> u64 {
    7_214_000_000 + 100_000 * c + 1_000 * s + j
}

fn rd64(b: &[u8], o: usize) -> f64 {
    f64::from_le_bytes(b[o..o + 8].try_into().unwrap())
}
fn rd32(b: &[u8], o: usize) -> f32 {
    f32::from_le_bytes(b[o..o + 4].try_into().unwrap())
}

fn load(
    dir: &Path,
    s: u64,
    p: &Par,
    j: usize,
    warm: u64,
    draws: usize,
    stride: u64,
) -> Result<Stream, String> {
    let name = format!("s{}-n6-c{}-j{:02}.zst", s, p.c, j);
    let path = dir.join(&name);
    if !path.is_file() {
        return Err(format!("missing stream {}", name));
    }
    let out = Command::new("zstd")
        .args([OsStr::new("-dc"), path.as_os_str()])
        .stdin(Stdio::null())
        .stderr(Stdio::null())
        .output()
        .map_err(|e| format!("cannot run zstd for {}: {}", name, e))?;
    if !out.status.success() {
        return Err(format!("zstd failed for {}: {}", name, out.status));
    }
    let data = out.stdout;
    let start = if (j / 2) % 2 == 0 { "hot" } else { "cold" };
    let hdr = format!(
        "N20v1 n={} beta={} seed={} start={} warm={} draws={} stride={}",
        N,
        p.beta,
        seed(p.c, s, j as u64),
        start,
        warm,
        draws,
        stride
    );
    let nl = data
        .iter()
        .position(|&b| b == b'\n')
        .ok_or(format!("no header newline in {}", name))?;
    if &data[..nl] != hdr.as_bytes() {
        return Err(format!(
            "header mismatch in {}: got {:?}, expected {:?}",
            name,
            String::from_utf8_lossy(&data[..nl]),
            hdr
        ));
    }
    let body = &data[nl + 1..];
    if body.len() != draws * REC {
        return Err(format!(
            "{}: body {} bytes, expected {} records of {} bytes",
            name,
            body.len(),
            draws,
            REC
        ));
    }
    let mut st = Stream {
        m: draws,
        z: Vec::with_capacity(2 * draws),
        cv: Vec::with_capacity(2 * draws * NB),
        diag: Vec::with_capacity(draws),
    };
    for i in 0..draws {
        let r = &body[i * REC..(i + 1) * REC];
        let cnt = u32::from_le_bytes(r[0..4].try_into().unwrap()) as u64;
        let exp = warm + (i as u64 + 1) * stride;
        if cnt != exp {
            return Err(format!(
                "{}: record {} counter {} expected {}",
                name, i, cnt, exp
            ));
        }
        let d = [rd64(r, 4), rd64(r, 12), rd64(r, 20)];
        if !d.iter().all(|v| v.is_finite()) {
            return Err(format!("{}: record {} nonfinite diagnostic", name, i));
        }
        st.diag.push(d);
        for b in 0..2 {
            let o = 28 + b * SL;
            let mut z = [0.0f64; 3];
            for a in 0..3 {
                let sv = rd64(r, o + 8 * a);
                if !sv.is_finite() {
                    return Err(format!("{}: record {} nonfinite winding sum", name, i));
                }
                z[a] = (sv / p.vs).clamp(-2.0, 2.0) / 2.0;
            }
            st.z.push(z);
            for k in 0..NB {
                let v = rd32(r, o + 24 + 4 * k);
                if !v.is_finite() {
                    return Err(format!("{}: record {} nonfinite block", name, i));
                }
                st.cv.push(v as f64 - p.m);
            }
        }
    }
    Ok(st)
}

fn load_group(
    dir: &Path,
    s: u64,
    p: &Par,
    j0: usize,
    warm: u64,
    draws: usize,
    stride: u64,
) -> Result<Vec<Stream>, String> {
    let mut v = Vec::with_capacity(4);
    for k in 0..4 {
        v.push(load(dir, s, p, j0 + k, warm, draws, stride)?);
    }
    Ok(v)
}

struct Series {
    wj: Vec<f64>,
    ww: Vec<f64>,
    sj: Vec<f64>,
    sw: Vec<f64>,
    df: Vec<f64>,
    hx: Vec<f64>,
    hm: Vec<f64>,
}

// F(x,y): x = time-0 slice of xs, y = time-n/2 slice of ys, draw i. Returns (winding part, H).
fn fpart(xs: &Stream, ys: &Stream, i: usize, u: f64) -> (f64, f64) {
    let a = xs.z[2 * i];
    let b = ys.z[2 * i + 1];
    let w = (1.5 / 3.0) * (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
    let va = &xs.cv[(2 * i) * NB..(2 * i + 1) * NB];
    let vb = &ys.cv[(2 * i + 1) * NB..(2 * i + 2) * NB];
    let mut s = 0.0;
    for k in 0..NB {
        s += va[k] * vb[k];
    }
    (w, if s / 216.0 > u { 1.0 } else { 0.0 })
}

// Boundary 1 = (x from x1, y from y1); boundary 2 = (x from x2, y from y2).
fn score(x1: &Stream, y1: &Stream, x2: &Stream, y2: &Stream, u: f64) -> Series {
    let m = x1.m;
    let mut s = Series {
        wj: Vec::with_capacity(m),
        ww: Vec::with_capacity(m),
        sj: Vec::with_capacity(m),
        sw: Vec::with_capacity(m),
        df: Vec::with_capacity(m),
        hx: Vec::with_capacity(m),
        hm: Vec::with_capacity(m),
    };
    for i in 0..m {
        let (w11, h11) = fpart(x1, y1, i, u);
        let (w22, h22) = fpart(x2, y2, i, u);
        let (w12, h12) = fpart(x1, y2, i, u);
        let (w21, h21) = fpart(x2, y1, i, u);
        let dw = (w11 + w22 - w12 - w21) / 2.0;
        let dj =
            ((w11 + h11 / 8.0) + (w22 + h22 / 8.0) - (w12 + h12 / 8.0) - (w21 + h21 / 8.0)) / 2.0;
        let wj = (-dj).exp();
        let ww = (-dw).exp();
        s.wj.push(wj);
        s.ww.push(ww);
        s.sj.push(dj.sinh());
        s.sw.push(dw.sinh());
        s.df.push(wj - ww);
        s.hx.push((h12 + h21) / 2.0);
        s.hm.push((h11 + h22) / 2.0);
    }
    s
}

fn mean(x: &[f64]) -> f64 {
    x.iter().sum::<f64>() / x.len() as f64
}
fn sem(x: &[f64]) -> Result<f64, String> {
    let n = x.len();
    if n < 2 {
        return Err("fewer than two means for a standard error".into());
    }
    let m = mean(x);
    let ss: f64 = x.iter().map(|v| (v - m) * (v - m)).sum();
    Ok((ss / (n - 1) as f64).sqrt() / (n as f64).sqrt())
}

#[derive(Default)]
struct Acc {
    unit: Vec<f64>,
    b1: Vec<f64>,
    b2: Vec<f64>,
}
impl Acc {
    fn push(&mut self, x: &[f64], b: usize) {
        self.unit.push(mean(x));
        for c in x.chunks_exact(b) {
            self.b1.push(mean(c));
        }
        for c in x.chunks_exact(2 * b) {
            self.b2.push(mean(c));
        }
    }
}
#[derive(Default)]
struct Accs {
    wj: Acc,
    ww: Acc,
    sj: Acc,
    sw: Acc,
    df: Acc,
    hx: Acc,
    hm: Acc,
}
impl Accs {
    fn push(&mut self, s: &Series, b: usize) {
        self.wj.push(&s.wj, b);
        self.ww.push(&s.ww, b);
        self.sj.push(&s.sj, b);
        self.sw.push(&s.sw, b);
        self.df.push(&s.df, b);
        self.hx.push(&s.hx, b);
        self.hm.push(&s.hm, b);
    }
}

fn report(label: &str, a: &Acc, b: usize) -> Result<(f64, f64), String> {
    let m = mean(&a.unit);
    let (s0, s1, s2) = (sem(&a.unit)?, sem(&a.b1)?, sem(&a.b2)?);
    let s = s0.max(s1).max(s2);
    println!("  {}: mean={:.17e} | SE_units={:.17e} (n={}) SE_batch{}={:.17e} (n={}) SE_batch{}={:.17e} (n={}) | SE=max={:.17e}",
        label, m, s0, a.unit.len(), b, s1, a.b1.len(), 2 * b, s2, a.b2.len(), s);
    Ok((m, s))
}

fn gate(name: &str, ok: bool, detail: String) -> bool {
    println!(
        "  GATE {}: {} | {}",
        name,
        if ok { "PASS" } else { "FAIL" },
        detail
    );
    ok
}

fn null_check(tag: &str, a: &Accs, b: usize) -> Result<bool, String> {
    let wj = report("W_joint", &a.wj, b)?;
    let sj = report("S_joint", &a.sj, b)?;
    let ww = report("W_winding", &a.ww, b)?;
    let sw = report("S_winding", &a.sw, b)?;
    report("W_joint-W_winding (paired)", &a.df, b)?;
    let hx = report("H prevalence (H12+H21)/2", &a.hx, b)?;
    report("H prevalence (H11+H22)/2 (descriptive)", &a.hm, b)?;
    let mut ok = true;
    for (nm, w, s) in [("joint", wj, sj), ("winding", ww, sw)] {
        let bs = 0.008f64.max(K * s.1);
        ok &= gate(
            &format!("{} {} |S|", tag, nm),
            s.0.abs() <= bs,
            format!("|S|={:.17e} bound={:.17e}", s.0.abs(), bs),
        );
        let up = w.0 + K * w.1;
        ok &= gate(
            &format!("{} {} W+3.8SE>=1", tag, nm),
            up >= 1.0,
            format!("W+3.8SE={:.17e}", up),
        );
    }
    ok &= gate(
        &format!("{} H prevalence in [0.30,0.70]", tag),
        hx.0 >= 0.30 && hx.0 <= 0.70,
        format!("H={:.17e}", hx.0),
    );
    Ok(ok)
}

fn tau(x: &[f64]) -> (f64, bool, bool, usize) {
    if x.iter().all(|v| *v == x[0]) {
        return (0.5, true, false, 0);
    }
    let m = mean(x);
    let d: Vec<f64> = x.iter().map(|v| v - m).collect();
    let den: f64 = d.iter().map(|v| v * v).sum();
    let rho = |k: usize| -> f64 {
        let mut s = 0.0;
        for i in 0..d.len() - k {
            s += d[i] * d[i + k];
        }
        s / den
    };
    let mut t = 0.5;
    let mut p = 0usize;
    loop {
        let a = 2 * p + 1;
        let b = a + 1;
        if b >= 128 || b >= d.len() {
            return (t, false, true, b);
        }
        let s = rho(a) + rho(b);
        if s <= 0.0 {
            return (t, false, false, a);
        }
        t += s;
        p += 1;
    }
}

fn hotcold(label: &str, pm: &[f64], floor: f64) -> Result<bool, String> {
    let hot: Vec<f64> = pm
        .iter()
        .enumerate()
        .filter(|(p, _)| p % 2 == 0)
        .map(|(_, v)| *v)
        .collect();
    let cold: Vec<f64> = pm
        .iter()
        .enumerate()
        .filter(|(p, _)| p % 2 == 1)
        .map(|(_, v)| *v)
        .collect();
    let (mh, mc) = (mean(&hot), mean(&cold));
    let (sh, sc) = (sem(&hot)?, sem(&cold)?);
    let diff = mh - mc;
    let bound = floor.max(K * (sh * sh + sc * sc).sqrt());
    Ok(gate(&format!("hot/cold {}", label), diff.abs() <= bound,
        format!("hot mean={:.17e} SE={:.17e} (n={}) cold mean={:.17e} SE={:.17e} (n={}) diff={:.17e} bound={:.17e}",
            mh, sh, hot.len(), mc, sc, cold.len(), diff, bound)))
}

fn run() -> Result<(), String> {
    let args: Vec<OsString> = env::args_os().skip(1).collect();
    let dir_os = match args.as_slice() {
        [c, d] if c.to_str() == Some("reduce") => d.clone(),
        _ => return Err("usage: reducer reduce RAW_DIR".into()),
    };
    let dir = Path::new(&dir_os);
    println!("YM-N21 reducer: record {} bytes, K={}", REC, K);

    // ---- Stage 3 pilot ----
    println!("== Stage 3 native pilot (c=1, 8 chains, warm=4096, draws=1024, stride=8) ==");
    let mut ser: Vec<(String, Vec<f64>, bool)> = Vec::new();
    for g in 0..2 {
        let st = load_group(dir, 3, &P1, 4 * g, 4096, 1024, 8)?;
        for lp in 0..2 {
            let (a, b) = (&st[2 * lp], &st[2 * lp + 1]);
            let s = score(a, a, b, b, P1.u);
            let pi = 2 * g + lp;
            ser.push((format!("pair {} W_joint", pi), s.wj, true));
            ser.push((format!("pair {} W_winding", pi), s.ww, false));
        }
        for k in 0..4 {
            for d in 0..3 {
                ser.push((
                    format!("chain {:02} {}", 4 * g + k, DN[d]),
                    st[k].diag.iter().map(|r| r[d]).collect(),
                    false,
                ));
            }
        }
    }
    if ser.len() != 32 {
        return Err("pilot series count is not 32".into());
    }
    let (mut maxt, mut cens, mut alljc) = (0.0f64, false, true);
    for (nm, x, joint) in &ser {
        let (t, c, ce, lag) = tau(x);
        println!(
            "  tau[{}] = {:.17e} constant={} censored={} stop_lag={}",
            nm, t, c, ce, lag
        );
        maxt = maxt.max(t);
        cens |= ce;
        if *joint && !c {
            alljc = false;
        }
    }
    let target = 4.0f64.max(8.0 * maxt);
    let mut bb: usize = 4;
    while (bb as f64) < target {
        bb *= 2;
    }
    println!("  max tau = {:.17e}, B = {}", maxt, bb);
    let mut pilot_ok = gate(
        "pilot not all joint weights constant",
        !alljc,
        format!("all_joint_constant={}", alljc),
    );
    pilot_ok &= gate(
        "pilot no censored series",
        !cens,
        format!("censored={}", cens),
    );
    pilot_ok &= gate("pilot B<=128", bb <= 128, format!("B={}", bb));
    println!(
        "  PILOT DECISION: {}",
        if pilot_ok { "PROCEED" } else { "HOLD" }
    );
    drop(ser);

    // ---- Stage 4 Haar null ----
    println!("== Stage 4 fresh Haar null (c=0, 16 chains, warm=2, draws=256, stride=1, B=8) ==");
    let mut ha = Accs::default();
    for g in 0..4 {
        let st = load_group(dir, 4, &P0, 4 * g, 2, 256, 1)?;
        for lp in 0..2 {
            let (a, b) = (&st[2 * lp], &st[2 * lp + 1]);
            ha.push(&score(a, a, b, b, P0.u), 8);
        }
    }
    let haar_ok = null_check("Haar", &ha, 8)?;
    println!("  HAAR GATES: {}", if haar_ok { "PASS" } else { "FAIL" });
    if !pilot_ok || !haar_ok {
        println!("RESULT: INCOMPLETE run, gate failed before production; no decision (INCONCLUSIVE_GATES)");
        return Ok(());
    }

    // ---- Stage 5 production ----
    let draws = 1024usize.max(16 * bb);
    let warm = 4096u64.max(32 * bb as u64);
    if draws % (2 * bb) != 0 {
        return Err("draws not divisible by 2B".into());
    }
    println!(
        "== Stage 5 production (c=1, 256 chains, warm={}, draws={}, stride=8, B={}) ==",
        warm, draws, bb
    );
    let mut pa = Accs::default();
    let mut qa = Accs::default();
    let mut dg: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for g in 0..64 {
        let st = load_group(dir, 5, &P1, 4 * g, warm, draws, 8)?;
        for lp in 0..2 {
            let (a, b) = (&st[2 * lp], &st[2 * lp + 1]);
            pa.push(&score(a, a, b, b, P1.u), bb);
            for d in 0..3 {
                let sc = if d == 2 { P1.vs } else { 1.0 };
                let v: Vec<f64> = (0..draws)
                    .map(|i| (a.diag[i][d] / sc + b.diag[i][d] / sc) / 2.0)
                    .collect();
                dg[d].push(mean(&v));
            }
        }
        qa.push(&score(&st[0], &st[1], &st[2], &st[3], P1.u), bb);
    }
    println!(" -- product null (quadruples (A,B,C,D): (x_A,y_B) with (x_C,y_D)) --");
    let prod_ok = null_check("product", &qa, bb)?;
    println!(" -- held-out pairs --");
    let wj = report("W_joint", &pa.wj, bb)?;
    report("W_winding", &pa.ww, bb)?;
    report("W_joint-W_winding (paired)", &pa.df, bb)?;
    report("S_joint", &pa.sj, bb)?;
    report("S_winding", &pa.sw, bb)?;
    report("H prevalence (H12+H21)/2", &pa.hx, bb)?;
    report("H prevalence (H11+H22)/2", &pa.hm, bb)?;
    println!(" -- hot/cold (independent pair means within start groups) --");
    let mut hc_ok = true;
    hc_ok &= hotcold("W_joint", &pa.wj.unit, 0.008)?;
    hc_ok &= hotcold("W_winding", &pa.ww.unit, 0.008)?;
    hc_ok &= hotcold("mean_block", &dg[1], 0.002)?;
    hc_ok &= hotcold("abs_temporal_line", &dg[0], 0.015)?;
    hc_ok &= hotcold("normalized_mean_abs_spatial_winding", &dg[2], 0.05)?;

    let hw = K * wj.1;
    let prec_ok = gate(
        "precision 0<3.8SE(W_joint)<=0.006",
        hw > 0.0 && hw <= 0.006,
        format!("half-width={:.17e}", hw),
    );
    let gates = pilot_ok && haar_ok && prod_ok && hc_ok;
    let eligible = gates && prec_ok;
    let (l, u) = (wj.0 - hw, wj.0 + hw);
    println!(
        "  all gates (pilot, Haar, product, hot/cold): {} | eligible: {}",
        gates, eligible
    );
    println!("  interval [L,U] = [{:.17e}, {:.17e}]", l, u);
    for (nm, d) in [
        ("1/45 (primary)", 1.0f64 / 45.0),
        ("1/80 (descriptive)", 1.0f64 / 80.0),
    ] {
        let t = (-d).exp();
        let cls = if !eligible {
            "INCONCLUSIVE_GATES"
        } else if u < t {
            "EXCLUDES"
        } else if l > t {
            "WITNESS_ABOVE"
        } else {
            "INCONCLUSIVE_INTERVAL"
        };
        println!(
            "  d={} exp(-d)={:.17e} U<exp(-d)={} L>exp(-d)={} CLASSIFICATION={}",
            nm,
            t,
            u < t,
            l > t,
            cls
        );
    }
    if eligible {
        println!(
            "  lower estimate for kappa = max(0,-log U) = {:.17e}",
            0.0f64.max(-u.ln())
        );
    } else {
        println!(
            "  lower estimate for kappa: not eligible{}",
            if gates && !prec_ok {
                " (precision gate failed)"
            } else {
                ""
            }
        );
    }
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("ERROR: {}", e);
        std::process::exit(2);
    }
}
