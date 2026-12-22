//! YM-NA1 blind second reducer. Standard library only.
//! Each run file is read twice: configuration rows, then cube rows.
//! Cube rows are reduced per configuration and are not stored.
//! `--without-center` drops the center family from selection only.

use std::env;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::process;

const LEVELS: usize = 4;
const COMPS: usize = 6;
const OBS: usize = LEVELS * COMPS;
const FAMILIES: usize = LEVELS * 3;
const BLOCKS: usize = 25;
const WS: [f64; 3] = [1.0, 0.5, 0.25];
const W_TOKENS: [&str; 3] = ["1", "1/2", "1/4"];
const KINDS: [&str; 3] = ["center", "broad", "momentum"];

fn usage() {
    eprintln!("usage: reduce_second FILE");
    eprintln!("       reduce_second --group NAME FILE...");
    eprintln!("       reduce_second --without-center FILE");
    eprintln!("       reduce_second --without-center --group NAME FILE...");
}

fn fail(msg: &str) -> ! {
    eprintln!("error: {msg}");
    process::exit(1);
}

fn fmt_f(x: f64) -> String {
    if x.is_nan() {
        "nan".to_string()
    } else if x.is_infinite() {
        if x.is_sign_negative() {
            "-inf".to_string()
        } else {
            "inf".to_string()
        }
    } else {
        format!("{x:.16e}")
    }
}

fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a.abs()
}

fn parse_f64(tok: &str, what: &str) -> Result<f64, String> {
    let v: f64 = tok
        .parse()
        .map_err(|_| format!("bad {what} value '{tok}'"))?;
    if !v.is_finite() {
        return Err(format!("non-finite {what} value '{tok}'"));
    }
    Ok(v)
}

fn parse_i64(tok: &str, what: &str) -> Result<i64, String> {
    tok.parse()
        .map_err(|_| format!("bad integer {what} value '{tok}'"))
}

fn family_name(fam: usize) -> String {
    let level = fam / 3;
    let kind = fam % 3;
    format!("L{level}_{}", KINDS[kind])
}

fn components(fam: usize, out: &mut [usize; 4]) -> usize {
    let level = fam / 3;
    let kind = fam % 3;
    let base = level * COMPS;
    match kind {
        0 => {
            out[0] = base;
            1
        }
        1 => {
            out[0] = base + 1;
            1
        }
        _ => {
            out[0] = base + 2;
            out[1] = base + 3;
            out[2] = base + 4;
            out[3] = base + 5;
            4
        }
    }
}

/// u = clamp(1/2 + (X - m) / (2 w s), 0, 1). If s is 0 the ramp is a step.
fn ramp_u(x: f64, m: f64, s: f64, w: f64) -> f64 {
    if !(s > 0.0) {
        return if x > m {
            1.0
        } else if x < m {
            0.0
        } else {
            0.5
        };
    }
    let z = 0.5 + (x - m) / (2.0 * w * s);
    z.clamp(0.0, 1.0)
}

fn sample_variance(xs: &[[f64; OBS]], idxs: &[usize], obs: usize, map: impl Fn(f64) -> f64) -> f64 {
    let n = idxs.len();
    let mut sum = 0.0;
    for &i in idxs {
        sum += map(xs[i][obs]);
    }
    let mean = sum / n as f64;
    let mut ss = 0.0;
    for &i in idxs {
        let d = map(xs[i][obs]) - mean;
        ss += d * d;
    }
    if ss < 0.0 {
        ss = 0.0;
    }
    ss / (n as f64 - 1.0)
}

fn median_of(xs: &[[f64; OBS]], idxs: &[usize], obs: usize) -> f64 {
    let mut v: Vec<f64> = idxs.iter().map(|&i| xs[i][obs]).collect();
    v.sort_by(|a, b| a.total_cmp(b));
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

fn mean_terms(sums: &[f64], cubes: &[usize], idxs: &[usize]) -> f64 {
    let mut t = 0.0;
    let mut c = 0.0;
    for &i in idxs {
        t += sums[i];
        c += cubes[i] as f64;
    }
    t / c
}

struct Meta {
    group: Option<String>,
    beta_token: Option<String>,
    beta: Option<f64>,
    n_side: Option<i64>,
    window: Option<i64>,
    side: Option<i64>,
    configs: Option<i64>,
    cubes: Option<i64>,
    steps_token: Option<String>,
    steps: Option<Vec<f64>>,
    tests: Option<i64>,
    seed: Option<String>,
}

impl Meta {
    fn new() -> Self {
        Self {
            group: None,
            beta_token: None,
            beta: None,
            n_side: None,
            window: None,
            side: None,
            configs: None,
            cubes: None,
            steps_token: None,
            steps: None,
            tests: None,
            seed: None,
        }
    }

    fn set_once_str(slot: &mut Option<String>, val: String, name: &str) -> Result<(), String> {
        if slot.is_some() {
            return Err(format!("duplicate header field {name}"));
        }
        *slot = Some(val);
        Ok(())
    }

    fn apply_pair(&mut self, key: &str, val: &str) -> Result<(), String> {
        match key {
            "group" => Self::set_once_str(&mut self.group, val.to_string(), key),
            "beta" => {
                if self.beta.is_some() {
                    return Err("duplicate header field beta".into());
                }
                let b = parse_f64(val, "beta")?;
                self.beta = Some(b);
                self.beta_token = Some(val.to_string());
                Ok(())
            }
            "n" => set_pos_int(&mut self.n_side, val, "n"),
            "window" => set_pos_int(&mut self.window, val, "window"),
            "side" => set_pos_int(&mut self.side, val, "side"),
            "configs" => set_pos_int(&mut self.configs, val, "configs"),
            "cubes" => set_pos_int(&mut self.cubes, val, "cubes"),
            "tests" => {
                if self.tests.is_some() {
                    return Err("duplicate header field tests".into());
                }
                let t = parse_i64(val, "tests")?;
                self.tests = Some(t);
                Ok(())
            }
            "steps" => {
                if self.steps.is_some() {
                    return Err("duplicate header field steps".into());
                }
                let mut steps = Vec::new();
                for part in val.split(',') {
                    let part = part.trim();
                    if part.is_empty() {
                        return Err("empty step in steps".into());
                    }
                    steps.push(parse_f64(part, "step")?);
                }
                if steps.len() != LEVELS {
                    return Err(format!(
                        "steps has {} values; this brief defines {LEVELS} levels",
                        steps.len()
                    ));
                }
                self.steps = Some(steps);
                self.steps_token = Some(val.to_string());
                Ok(())
            }
            "seed" => Self::set_once_str(&mut self.seed, val.to_string(), key),
            // The brief allows other settings and says they are not needed.
            _ => Ok(()),
        }
    }

    fn finish(&self) -> Result<Header, String> {
        let need = |name: &str, v: &Option<i64>| -> Result<i64, String> {
            v.ok_or_else(|| format!("missing header field {name}"))
        };
        let tests = need("tests", &self.tests)?;
        if tests != COMPS as i64 {
            return Err(format!(
                "tests is {tests}; this brief defines {COMPS} components"
            ));
        }
        Ok(Header {
            group: self
                .group
                .clone()
                .ok_or_else(|| "missing header field group".to_string())?,
            beta_token: self
                .beta_token
                .clone()
                .ok_or_else(|| "missing header field beta".to_string())?,
            beta: self.beta.ok_or_else(|| "missing header field beta".to_string())?,
            n_side: need("n", &self.n_side)?,
            window: need("window", &self.window)?,
            side: need("side", &self.side)?,
            configs: need("configs", &self.configs)?,
            cubes: need("cubes", &self.cubes)?,
            steps_token: self
                .steps_token
                .clone()
                .ok_or_else(|| "missing header field steps".to_string())?,
            seed: self
                .seed
                .clone()
                .ok_or_else(|| "missing header field seed".to_string())?,
        })
    }
}

struct Header {
    group: String,
    beta_token: String,
    beta: f64,
    n_side: i64,
    window: i64,
    side: i64,
    configs: i64,
    cubes: i64,
    steps_token: String,
    seed: String,
}

struct Loaded {
    header: Header,
    xs: Vec<[f64; OBS]>,
    /// Sum over full cubes of (X - Xc)^2 / (2 q), per config, per observable.
    lin: Vec<[f64; OBS]>,
    half: Vec<[f64; OBS]>,
    /// Sum over full cubes of (Xc - X) / q.
    chk: Vec<[f64; OBS]>,
    /// Ramp sums. Index obs * 6 + variant. Variants 0..2 use this half's (m, s);
    /// variants 3..5 use the other half's (m, s). w order is 1, 1/2, 1/4.
    ramp: Vec<[f64; OBS * 6]>,
    cubes_full: Vec<usize>,
    half_present: bool,
    q_above: u64,
    z_out: u64,
    m_a: [f64; OBS],
    s_a: [f64; OBS],
    m_b: [f64; OBS],
    s_b: [f64; OBS],
    idx_a: Vec<usize>,
    idx_b: Vec<usize>,
    n4inv: f64,
}

/// `# YM-NA1 window v1` is a banner, not header pairs. The token count is odd,
/// so the line cannot be `name value` pairs. It is accepted only as line 1.
fn is_title_line(line: &str) -> bool {
    let Some(rest) = line.trim().strip_prefix('#') else {
        return false;
    };
    let toks: Vec<&str> = rest.split_whitespace().collect();
    !toks.is_empty() && toks[0] == "YM-NA1" && toks.len() % 2 == 1
}

fn header_line(meta: &mut Meta, line: &str) -> Result<bool, String> {
    let rest = line.trim().trim_start_matches('#').trim();
    if rest.is_empty() {
        return Ok(false);
    }
    if rest == "END" {
        return Ok(true);
    }
    if rest == "columns" || rest.starts_with("columns:") || rest.starts_with("columns ") {
        return Ok(false);
    }
    let toks: Vec<&str> = rest.split_whitespace().collect();
    if toks.len() % 2 != 0 {
        return Err(format!("header line is not name/value pairs: {line}"));
    }
    for pair in toks.chunks(2) {
        meta.apply_pair(pair[0], pair[1])?;
    }
    Ok(false)
}

fn load_file(path: &str) -> Result<Loaded, String> {
    let file = File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let reader = BufReader::new(file);
    let mut meta = Meta::new();
    let mut o_rows: Vec<(usize, [f64; OBS])> = Vec::new();
    let mut seen_end = false;

    for (lineno, line_res) in reader.lines().enumerate() {
        let line = line_res.map_err(|e| format!("{path}: {e}"))?;
        let trimmed = line.trim();
        if is_title_line(trimmed) {
            if lineno == 0 {
                continue;
            }
            return Err(format!(
                "{path}: line {}: title line starting with '# YM-NA1' is only allowed as the first line",
                lineno + 1
            ));
        }
        if trimmed.is_empty() {
            continue;
        }
        if seen_end {
            return Err(format!("{path}: data after # END"));
        }
        if trimmed.starts_with('#') {
            seen_end = header_line(&mut meta, trimmed)?;
            continue;
        }
        let toks: Vec<&str> = trimmed.split_whitespace().collect();
        if toks.is_empty() {
            continue;
        }
        match toks[0] {
            "O" => {
                if toks.len() != 3 + OBS {
                    return Err(format!(
                        "{path}: line {}: O line has {} fields, expected {}",
                        lineno + 1,
                        toks.len(),
                        3 + OBS
                    ));
                }
                let i = parse_i64(toks[1], "config index").map_err(|e| format!("{path}: {e}"))?;
                if i < 0 {
                    return Err(format!("{path}: negative configuration index {i}"));
                }
                let _p = parse_f64(toks[2], "plaquette").map_err(|e| format!("{path}: {e}"))?;
                let mut row = [0.0; OBS];
                for k in 0..OBS {
                    row[k] = parse_f64(toks[3 + k], "observable")
                        .map_err(|e| format!("{path}: line {}: {e}", lineno + 1))?;
                }
                o_rows.push((i as usize, row));
            }
            "Z" => {}
            other => {
                return Err(format!(
                    "{path}: line {}: unrecognized record '{other}'",
                    lineno + 1
                ));
            }
        }
    }
    if !seen_end {
        return Err(format!("{path}: incomplete file: missing # END"));
    }
    let header = meta.finish().map_err(|e| format!("{path}: {e}"))?;
    let n_cfg = header.configs;
    if n_cfg % 2 != 0 {
        return Err(format!(
            "{path}: N={n_cfg} is odd; the two halves are not defined"
        ));
    }
    let half = (n_cfg / 2) as usize;
    if half < BLOCKS {
        return Err(format!(
            "{path}: half length {half} < {BLOCKS}; cannot form {BLOCKS} blocks"
        ));
    }
    let n_cfg_us = n_cfg as usize;
    if o_rows.len() != n_cfg_us {
        return Err(format!(
            "{path}: header configs={n_cfg} but found {} O records",
            o_rows.len()
        ));
    }
    let mut xs = vec![[0.0; OBS]; n_cfg_us];
    let mut seen = vec![false; n_cfg_us];
    for (i, row) in o_rows {
        if i >= n_cfg_us {
            return Err(format!("{path}: configuration index {i} is outside 0..{n_cfg}"));
        }
        if seen[i] {
            return Err(format!("{path}: duplicate configuration index {i}"));
        }
        seen[i] = true;
        xs[i] = row;
    }

    let idx_a: Vec<usize> = (0..half).collect();
    let idx_b: Vec<usize> = (half..n_cfg_us).collect();
    let mut m_a = [0.0; OBS];
    let mut s_a = [0.0; OBS];
    let mut m_b = [0.0; OBS];
    let mut s_b = [0.0; OBS];
    for obs in 0..OBS {
        m_a[obs] = median_of(&xs, &idx_a, obs);
        m_b[obs] = median_of(&xs, &idx_b, obs);
        s_a[obs] = sample_variance(&xs, &idx_a, obs, |x| x).sqrt();
        s_b[obs] = sample_variance(&xs, &idx_b, obs, |x| x).sqrt();
    }

    let mut lin = vec![[0.0; OBS]; n_cfg_us];
    let mut half_acc = vec![[0.0; OBS]; n_cfg_us];
    let mut chk = vec![[0.0; OBS]; n_cfg_us];
    let mut ramp = vec![[0.0; OBS * 6]; n_cfg_us];
    let mut cubes_full = vec![0usize; n_cfg_us];
    let mut cubes_half = vec![0usize; n_cfg_us];
    let mut q_above = 0u64;
    let mut z_out = 0u64;
    let z_lo = 1 - header.n_side;
    let z_hi = header.window - 1;

    let file2 = File::open(path).map_err(|e| format!("{path}: {e}"))?;
    let reader2 = BufReader::new(file2);
    for (lineno, line_res) in reader2.lines().enumerate() {
        let line = line_res.map_err(|e| format!("{path}: {e}"))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with('O') {
            continue;
        }
        if !trimmed.starts_with('Z') {
            return Err(format!(
                "{path}: line {}: unrecognized record",
                lineno + 1
            ));
        }
        let toks: Vec<&str> = trimmed.split_whitespace().collect();
        if toks.len() != 8 + OBS {
            return Err(format!(
                "{path}: line {}: Z line has {} fields, expected {}",
                lineno + 1,
                toks.len(),
                8 + OBS
            ));
        }
        let i = parse_i64(toks[1], "config index").map_err(|e| format!("{path}: {e}"))?;
        if i < 0 || (i as usize) >= n_cfg_us {
            return Err(format!(
                "{path}: line {}: configuration index {i} is outside 0..{n_cfg}",
                lineno + 1
            ));
        }
        let i = i as usize;
        let mut z = [0i64; 4];
        for k in 0..4 {
            z[k] = parse_i64(toks[2 + k], "corner").map_err(|e| format!("{path}: {e}"))?;
            if z[k] < z_lo || z[k] > z_hi {
                z_out += 1;
            }
        }
        let q = parse_f64(toks[6], "q").map_err(|e| format!("{path}: line {}: {e}", lineno + 1))?;
        if !(q > 0.0) {
            return Err(format!("{path}: line {}: q must be positive", lineno + 1));
        }
        if q > 1.0 {
            q_above += 1;
        }
        let tag = toks[7];
        if tag != "full" && tag != "half" {
            return Err(format!(
                "{path}: line {}: unknown cube tag '{tag}'",
                lineno + 1
            ));
        }
        let mut xc = [0.0; OBS];
        for k in 0..OBS {
            xc[k] = parse_f64(toks[8 + k], "observable")
                .map_err(|e| format!("{path}: line {}: {e}", lineno + 1))?;
        }
        if tag == "half" {
            for obs in 0..OBS {
                let d = xs[i][obs] - xc[obs];
                half_acc[i][obs] += d * d / (2.0 * q);
            }
            cubes_half[i] += 1;
            continue;
        }
        let own_a = i < half;
        for obs in 0..OBS {
            let x = xs[i][obs];
            let d = x - xc[obs];
            lin[i][obs] += d * d / (2.0 * q);
            chk[i][obs] += (xc[obs] - x) / q;
            for wi in 0..3 {
                let w = WS[wi];
                let (m_own, s_own, m_oth, s_oth) = if own_a {
                    (m_a[obs], s_a[obs], m_b[obs], s_b[obs])
                } else {
                    (m_b[obs], s_b[obs], m_a[obs], s_a[obs])
                };
                let ui = ramp_u(x, m_own, s_own, w);
                let uc = ramp_u(xc[obs], m_own, s_own, w);
                let du = ui - uc;
                ramp[i][obs * 6 + wi] += du * du / (2.0 * q);
                let ui = ramp_u(x, m_oth, s_oth, w);
                let uc = ramp_u(xc[obs], m_oth, s_oth, w);
                let du = ui - uc;
                ramp[i][obs * 6 + 3 + wi] += du * du / (2.0 * q);
            }
        }
        cubes_full[i] += 1;
    }

    let c_header = header.cubes as usize;
    for i in 0..n_cfg_us {
        if cubes_full[i] != c_header {
            return Err(format!(
                "{path}: configuration {i} has {} full cubes, header cubes={}",
                cubes_full[i], header.cubes
            ));
        }
    }
    let half_nonzero = cubes_half.iter().filter(|&&c| c > 0).count();
    let half_present = if half_nonzero == 0 {
        false
    } else if half_nonzero == n_cfg_us && cubes_half.iter().all(|&c| c == c_header) {
        true
    } else {
        return Err(format!(
            "{path}: half records do not cover every configuration with cubes={}",
            header.cubes
        ));
    };

    let n4inv = 1.0 / (header.n_side as f64).powi(4);
    Ok(Loaded {
        header,
        xs,
        lin,
        half: half_acc,
        chk,
        ramp,
        cubes_full,
        half_present,
        q_above,
        z_out,
        m_a,
        s_a,
        m_b,
        s_b,
        idx_a,
        idx_b,
        n4inv,
    })
}

fn set_pos_int(slot: &mut Option<i64>, val: &str, name: &str) -> Result<(), String> {
    if slot.is_some() {
        return Err(format!("duplicate header field {name}"));
    }
    let v = parse_i64(val, name)?;
    if v <= 0 {
        return Err(format!("{name} must be positive"));
    }
    *slot = Some(v);
    Ok(())
}

fn family_linear(
    data: &Loaded,
    idxs: &[usize],
    fam: usize,
    s_train: &[f64; OBS],
) -> Option<(f64, f64)> {
    let mut comp = [0usize; 4];
    let k = components(fam, &mut comp);
    let momentum = fam % 3 == 2;
    if momentum {
        for j in 0..k {
            if !(s_train[comp[j]] > 0.0) {
                return None;
            }
        }
    }
    let mut v = 0.0;
    let mut e = 0.0;
    for j in 0..k {
        let obs = comp[j];
        let scale = if momentum {
            1.0 / (s_train[obs] * s_train[obs])
        } else {
            1.0
        };
        let var = sample_variance(&data.xs, idxs, obs, |x| x);
        v += 4.0 * var * scale;
        let sums: Vec<f64> = idxs.iter().map(|&i| data.lin[i][obs]).collect();
        let cubes: Vec<usize> = idxs.iter().map(|&i| data.cubes_full[i]).collect();
        let id: Vec<usize> = (0..idxs.len()).collect();
        let mean_t = mean_terms(&sums, &cubes, &id);
        e += 4.0 * data.n4inv * mean_t * scale;
    }
    Some((v / k as f64, e / k as f64))
}

fn family_ramp(
    data: &Loaded,
    idxs: &[usize],
    fam: usize,
    wi: usize,
    m: &[f64; OBS],
    s: &[f64; OBS],
    own_variant: bool,
) -> Option<(f64, f64)> {
    let mut comp = [0usize; 4];
    let k = components(fam, &mut comp);
    for j in 0..k {
        if !(s[comp[j]] > 0.0) {
            return None;
        }
    }
    let variant = if own_variant { wi } else { 3 + wi };
    let w = WS[wi];
    let mut v = 0.0;
    let mut e = 0.0;
    for j in 0..k {
        let obs = comp[j];
        let mo = m[obs];
        let so = s[obs];
        let var = sample_variance(&data.xs, idxs, obs, |x| ramp_u(x, mo, so, w));
        v += 4.0 * var;
        let sums: Vec<f64> = idxs
            .iter()
            .map(|&i| data.ramp[i][obs * 6 + variant])
            .collect();
        let cubes: Vec<usize> = idxs.iter().map(|&i| data.cubes_full[i]).collect();
        let id: Vec<usize> = (0..idxs.len()).collect();
        let mean_t = mean_terms(&sums, &cubes, &id);
        e += 4.0 * data.n4inv * mean_t;
    }
    Some((v / k as f64, e / k as f64))
}

fn without_block(idxs: &[usize], block: usize) -> Result<Vec<usize>, String> {
    let m = idxs.len();
    let mut counts = [0usize; BLOCKS];
    for local in 0..m {
        let b = (BLOCKS * local) / m;
        if b >= BLOCKS {
            return Err(format!("block index {b} out of range"));
        }
        counts[b] += 1;
    }
    if counts.iter().any(|&c| c == 0) {
        return Err("an evaluation block is empty".into());
    }
    let mut out = Vec::with_capacity(m - counts[block]);
    for (local, &gi) in idxs.iter().enumerate() {
        if (BLOCKS * local) / m != block {
            out.push(gi);
        }
    }
    Ok(out)
}

fn jackknife_se(theta: &[f64]) -> Result<f64, String> {
    if theta.len() != BLOCKS {
        return Err(format!("jackknife used {} blocks", theta.len()));
    }
    if theta.iter().any(|t| !t.is_finite()) {
        return Err("jackknife replicate is not finite".into());
    }
    let g = BLOCKS as f64;
    let mean = theta.iter().sum::<f64>() / g;
    let mut ss = 0.0;
    for &t in theta {
        let d = t - mean;
        ss += d * d;
    }
    Ok((((g - 1.0) / g) * ss).sqrt())
}

struct Direction {
    family: usize,
    ln_r: f64,
    ln_r_err: f64,
    ramp_fam: usize,
    ramp_w: usize,
    ln_omega: f64,
    ln_omega_err: f64,
}

fn center_family(fam: usize) -> bool {
    fam % 3 == 0
}

fn one_direction(data: &Loaded, train_is_a: bool, without_center: bool) -> Result<Direction, String> {
    let (train, eval, m_train, s_train) = if train_is_a {
        (&data.idx_a, &data.idx_b, &data.m_a, &data.s_a)
    } else {
        (&data.idx_b, &data.idx_a, &data.m_b, &data.s_b)
    };

    let mut best_r: Option<(usize, f64)> = None;
    for fam in 0..FAMILIES {
        // Center is k = 0. Skipping it leaves 8 families: broad and momentum
        // at each of the 4 levels. Ramp selection below then sees 24 ramps.
        if without_center && center_family(fam) {
            continue;
        }
        let Some((v, e)) = family_linear(data, train, fam, s_train) else {
            continue;
        };
        if !(v > 0.0 && e >= 0.0) {
            continue;
        }
        let r = e / v;
        if !r.is_finite() {
            continue;
        }
        match best_r {
            None => best_r = Some((fam, r)),
            Some((_, br)) if r < br => best_r = Some((fam, r)),
            _ => {}
        }
    }
    let family = best_r
        .map(|(f, _)| f)
        .ok_or_else(|| "no linear family with a finite nonnegative R on the training half".to_string())?;

    let mut best_o: Option<(usize, usize, f64)> = None;
    for fam in 0..FAMILIES {
        if without_center && center_family(fam) {
            continue;
        }
        for wi in 0..3 {
            let Some((v, e)) = family_ramp(data, train, fam, wi, m_train, s_train, true) else {
                continue;
            };
            if !(v >= 0.6 && e >= 0.0) {
                continue;
            }
            let omega = e / (v - 0.5);
            if !omega.is_finite() {
                continue;
            }
            match best_o {
                None => best_o = Some((fam, wi, omega)),
                Some((_, _, bo)) if omega < bo => best_o = Some((fam, wi, omega)),
                _ => {}
            }
        }
    }
    let (ramp_fam, ramp_w) = best_o
        .map(|(f, w, _)| (f, w))
        .ok_or_else(|| "no ramp with V >= 0.6 and a finite Omega on the training half".to_string())?;

    let (v_e, e_e) = family_linear(data, eval, family, s_train)
        .ok_or_else(|| "chosen linear family is undefined on the evaluation half".to_string())?;
    if !(v_e > 0.0 && e_e > 0.0) {
        return Err("chosen linear family has nonpositive V or E on the evaluation half".into());
    }
    let ln_r = (e_e / v_e).ln();
    if !ln_r.is_finite() {
        return Err("ln R on the evaluation half is not finite".into());
    }

    let mut thetas = Vec::with_capacity(BLOCKS);
    for b in 0..BLOCKS {
        let subset = without_block(eval, b)?;
        let (v, e) = family_linear(data, &subset, family, s_train)
            .ok_or_else(|| "chosen linear family is undefined in a jackknife replicate".to_string())?;
        if !(v > 0.0 && e > 0.0) {
            return Err("jackknife replicate has nonpositive linear V or E".into());
        }
        thetas.push((e / v).ln());
    }
    let ln_r_err = jackknife_se(&thetas)?;

    let (v_o, e_o) = family_ramp(data, eval, ramp_fam, ramp_w, m_train, s_train, false)
        .ok_or_else(|| "chosen ramp is undefined on the evaluation half".to_string())?;
    if !(v_o > 0.5 && e_o > 0.0) {
        return Err(format!(
            "chosen ramp {} w={} (train {}) has V={v_o} and E={e_o} on the evaluation half; Omega is undefined",
            family_name(ramp_fam),
            W_TOKENS[ramp_w],
            if train_is_a { "A" } else { "B" }
        ));
    }
    let ln_omega = (e_o / (v_o - 0.5)).ln();
    if !ln_omega.is_finite() {
        return Err("ln Omega on the evaluation half is not finite".into());
    }
    let mut thetas_o = Vec::with_capacity(BLOCKS);
    for b in 0..BLOCKS {
        let subset = without_block(eval, b)?;
        let (v, e) = family_ramp(data, &subset, ramp_fam, ramp_w, m_train, s_train, false)
            .ok_or_else(|| "chosen ramp is undefined in a jackknife replicate".to_string())?;
        if !(v > 0.5 && e > 0.0) {
            return Err("jackknife replicate has undefined Omega".into());
        }
        thetas_o.push((e / (v - 0.5)).ln());
    }
    let ln_omega_err = jackknife_se(&thetas_o)?;

    Ok(Direction {
        family,
        ln_r,
        ln_r_err,
        ramp_fam,
        ramp_w,
        ln_omega,
        ln_omega_err,
    })
}

struct CheckA {
    level: usize,
    k: usize,
    z: f64,
    mean: f64,
    se: f64,
}

struct CheckB {
    name: String,
    defined: bool,
    e_full: f64,
    e_half: f64,
    diff: f64,
    diff_err: f64,
    rel: f64,
    rel_err: f64,
}

struct CheckC {
    level: usize,
    k: usize,
    tau: Option<f64>,
    window: Option<usize>,
    rho1: Option<f64>,
    hit_cap: bool,
}

struct Reduced {
    path: String,
    without_center: bool,
    loaded_group: String,
    beta_token: String,
    beta_bits: u64,
    n_side: i64,
    window: i64,
    side: i64,
    configs: i64,
    cubes: i64,
    steps_token: String,
    seed: String,
    j_num: i64,
    j_den: i64,
    ab: Direction,
    ba: Direction,
    ln_r: f64,
    ln_r_err: f64,
    upper_r: f64,
    ln_omega: f64,
    ln_omega_err: f64,
    upper_omega: f64,
    check_a: Vec<CheckA>,
    check_b: Vec<CheckB>,
    half_present: bool,
    check_c: Vec<CheckC>,
    q_above: u64,
    z_out: u64,
}

fn step_label(token: &str, level: usize) -> String {
    let parts: Vec<&str> = token.split(',').map(|s| s.trim()).collect();
    if level < parts.len() {
        parts[level].to_string()
    } else {
        format!("{level}")
    }
}

fn checks_a(data: &Loaded) -> Vec<CheckA> {
    let n = data.xs.len();
    let mut out = Vec::with_capacity(OBS);
    for obs in 0..OBS {
        let mut sum = 0.0;
        for i in 0..n {
            sum += data.chk[i][obs];
        }
        let mean = sum / n as f64;
        let mut ss = 0.0;
        for i in 0..n {
            let d = data.chk[i][obs] - mean;
            ss += d * d;
        }
        let se = (ss / (n as f64 - 1.0) / n as f64).sqrt();
        let z = if mean == 0.0 {
            0.0
        } else if se == 0.0 {
            if mean > 0.0 {
                f64::INFINITY
            } else {
                f64::NEG_INFINITY
            }
        } else {
            mean / se
        };
        out.push(CheckA {
            level: obs / COMPS,
            k: obs % COMPS,
            z,
            mean,
            se,
        });
    }
    out
}

fn checks_b(data: &Loaded) -> Vec<CheckB> {
    let n = data.xs.len();
    let all: Vec<usize> = (0..n).collect();
    let mut s_full = [0.0; OBS];
    for obs in 0..OBS {
        s_full[obs] = sample_variance(&data.xs, &all, obs, |x| x).sqrt();
    }
    let mut out = Vec::with_capacity(FAMILIES);
    for fam in 0..FAMILIES {
        let name = family_name(fam);
        let mut comp = [0usize; 4];
        let k = components(fam, &mut comp);
        let momentum = fam % 3 == 2;
        if momentum && (0..k).any(|j| !(s_full[comp[j]] > 0.0)) {
            out.push(CheckB {
                name,
                defined: false,
                e_full: f64::NAN,
                e_half: f64::NAN,
                diff: f64::NAN,
                diff_err: f64::NAN,
                rel: f64::NAN,
                rel_err: f64::NAN,
            });
            continue;
        }
        let mut gf = vec![0.0; n];
        let mut gh = vec![0.0; n];
        for i in 0..n {
            let mut sf = 0.0;
            let mut sh = 0.0;
            for j in 0..k {
                let obs = comp[j];
                let scale = if momentum {
                    1.0 / (s_full[obs] * s_full[obs])
                } else {
                    1.0
                };
                let c = data.cubes_full[i] as f64;
                sf += data.lin[i][obs] / c * scale;
                sh += data.half[i][obs] / c * scale;
            }
            gf[i] = sf / k as f64;
            gh[i] = sh / k as f64;
        }
        let mean = |v: &[f64]| v.iter().sum::<f64>() / n as f64;
        let mean_f = mean(&gf);
        let mean_h = mean(&gh);
        let mut ss = 0.0;
        for i in 0..n {
            let d = (gf[i] - gh[i]) - (mean_f - mean_h);
            ss += d * d;
        }
        let se = (ss / (n as f64 - 1.0)).sqrt() / (n as f64).sqrt();
        let e_full = 4.0 * data.n4inv * mean_f;
        let e_half = 4.0 * data.n4inv * mean_h;
        let diff = e_full - e_half;
        let diff_err = 4.0 * data.n4inv * se;
        if e_full == 0.0 {
            out.push(CheckB {
                name,
                defined: false,
                e_full,
                e_half,
                diff,
                diff_err,
                rel: f64::NAN,
                rel_err: f64::NAN,
            });
            continue;
        }
        out.push(CheckB {
            name,
            defined: true,
            e_full,
            e_half,
            diff,
            diff_err,
            rel: diff / e_full,
            rel_err: diff_err / e_full.abs(),
        });
    }
    out
}

fn checks_c(data: &Loaded) -> Vec<CheckC> {
    let n = data.xs.len();
    let mut out = Vec::with_capacity(OBS);
    for obs in 0..OBS {
        let mut sum = 0.0;
        for i in 0..n {
            sum += data.xs[i][obs];
        }
        let mean = sum / n as f64;
        let mut dev = vec![0.0; n];
        let mut ss = 0.0;
        for i in 0..n {
            dev[i] = data.xs[i][obs] - mean;
            ss += dev[i] * dev[i];
        }
        if ss == 0.0 {
            out.push(CheckC {
                level: obs / COMPS,
                k: obs % COMPS,
                tau: None,
                window: None,
                rho1: None,
                hit_cap: false,
            });
            continue;
        }
        let g0 = ss / n as f64;
        let rho = |t: usize| -> f64 {
            let mut s = 0.0;
            for i in 0..(n - t) {
                s += dev[i] * dev[i + t];
            }
            (s / (n - t) as f64) / g0
        };
        let rho1 = if n >= 2 { Some(rho(1)) } else { None };
        // Wolff's integrated time, cut by Geyer's initial positive sequence.
        // Pairs (rho(1)+rho(2)), (rho(3)+rho(4)), ... while the pair is positive.
        // Lags stop at floor(N/2).
        let mut tau = 0.5;
        let mut w = 0usize;
        let mut hit_cap = false;
        let mut kpair = 0usize;
        let max_lag = n / 2;
        loop {
            let t1 = 2 * kpair + 1;
            let t2 = 2 * kpair + 2;
            if t2 > max_lag || t2 >= n {
                if t1 <= max_lag && kpair > 0 {
                    hit_cap = true;
                }
                break;
            }
            let pair = rho(t1) + rho(t2);
            if pair > 0.0 {
                tau += pair;
                w = t2;
                kpair += 1;
                if t2 == max_lag {
                    hit_cap = true;
                    break;
                }
            } else {
                break;
            }
        }
        out.push(CheckC {
            level: obs / COMPS,
            k: obs % COMPS,
            tau: Some(tau),
            window: Some(w),
            rho1,
            hit_cap,
        });
    }
    out
}

fn reduce_path(path: &str, without_center: bool) -> Result<Reduced, String> {
    let data = load_file(path)?;
    let ab = one_direction(&data, true, without_center)?;
    let ba = one_direction(&data, false, without_center)?;
    let ln_r = 0.5 * (ab.ln_r + ba.ln_r);
    let ln_r_err = 0.5 * (ab.ln_r_err + ba.ln_r_err);
    let ln_omega = 0.5 * (ab.ln_omega + ba.ln_omega);
    let ln_omega_err = 0.5 * (ab.ln_omega_err + ba.ln_omega_err);
    let g = gcd(data.header.window, data.header.n_side);
    let check_a = checks_a(&data);
    let check_c = checks_c(&data);
    let check_b = if data.half_present {
        checks_b(&data)
    } else {
        Vec::new()
    };
    let h = &data.header;
    Ok(Reduced {
        path: path.to_string(),
        without_center,
        loaded_group: h.group.clone(),
        beta_token: h.beta_token.clone(),
        beta_bits: h.beta.to_bits(),
        n_side: h.n_side,
        window: h.window,
        side: h.side,
        configs: h.configs,
        cubes: h.cubes,
        steps_token: h.steps_token.clone(),
        seed: h.seed.clone(),
        j_num: data.header.window / g,
        j_den: data.header.n_side / g,
        upper_r: (ln_r + 3.0 * ln_r_err).exp(),
        upper_omega: (ln_omega + 3.0 * ln_omega_err).exp(),
        ln_r,
        ln_r_err,
        ln_omega,
        ln_omega_err,
        check_a,
        check_b,
        half_present: data.half_present,
        check_c,
        q_above: data.q_above,
        z_out: data.z_out,
        ab,
        ba,
    })
}

fn print_direction_family(prefix: &str, fam: usize, steps: &str) {
    let level = fam / 3;
    println!(
        "{prefix} {} step={}",
        family_name(fam),
        step_label(steps, level)
    );
}

fn print_run(r: &Reduced) {
    println!("reducer YM-NA1-second");
    if r.without_center {
        println!("mode without_center");
    }
    println!("file {}", r.path);
    println!("group {}", r.loaded_group);
    println!("beta {}", r.beta_token);
    println!("n {}", r.n_side);
    println!("window {}", r.window);
    println!("side {}", r.side);
    println!("J {}/{}", r.j_num, r.j_den);
    println!("configs {}", r.configs);
    println!("cubes {}", r.cubes);
    println!("steps {}", r.steps_token);
    println!("tests {COMPS}");
    println!("seed {}", r.seed);
    print_direction_family("linear_AB", r.ab.family, &r.steps_token);
    print_direction_family("linear_BA", r.ba.family, &r.steps_token);
    println!("ln_R_AB {}", fmt_f(r.ab.ln_r));
    println!("ln_R_AB_err {}", fmt_f(r.ab.ln_r_err));
    println!("ln_R_BA {}", fmt_f(r.ba.ln_r));
    println!("ln_R_BA_err {}", fmt_f(r.ba.ln_r_err));
    println!("ln_R {}", fmt_f(r.ln_r));
    println!("ln_R_err {}", fmt_f(r.ln_r_err));
    println!("upper_R {}", fmt_f(r.upper_r));
    println!(
        "ramp_AB {} w={} step={}",
        family_name(r.ab.ramp_fam),
        W_TOKENS[r.ab.ramp_w],
        step_label(&r.steps_token, r.ab.ramp_fam / 3)
    );
    println!(
        "ramp_BA {} w={} step={}",
        family_name(r.ba.ramp_fam),
        W_TOKENS[r.ba.ramp_w],
        step_label(&r.steps_token, r.ba.ramp_fam / 3)
    );
    println!("ln_Omega_AB {}", fmt_f(r.ab.ln_omega));
    println!("ln_Omega_AB_err {}", fmt_f(r.ab.ln_omega_err));
    println!("ln_Omega_BA {}", fmt_f(r.ba.ln_omega));
    println!("ln_Omega_BA_err {}", fmt_f(r.ba.ln_omega_err));
    println!("ln_Omega {}", fmt_f(r.ln_omega));
    println!("ln_Omega_err {}", fmt_f(r.ln_omega_err));
    println!("upper_Omega {}", fmt_f(r.upper_omega));
    for c in &r.check_a {
        println!(
            "check_a {} {} {} {} {}",
            c.level,
            c.k,
            fmt_f(c.z),
            fmt_f(c.mean),
            fmt_f(c.se)
        );
    }
    if !r.half_present {
        println!("check_b none");
    } else {
        for c in &r.check_b {
            if !c.defined {
                println!("check_b {} undefined", c.name);
            } else {
                println!(
                    "check_b {} {} {} {} {} {} {}",
                    c.name,
                    fmt_f(c.e_full),
                    fmt_f(c.e_half),
                    fmt_f(c.diff),
                    fmt_f(c.diff_err),
                    fmt_f(c.rel),
                    fmt_f(c.rel_err)
                );
            }
        }
    }
    let mut any_anom = false;
    for c in &r.check_c {
        match (c.tau, c.window, c.rho1) {
            (Some(tau), Some(w), Some(rho1)) => {
                println!(
                    "check_c {} {} {} {w} {}",
                    c.level,
                    c.k,
                    fmt_f(tau),
                    fmt_f(rho1)
                );
            }
            _ => println!("check_c {} {} undefined undefined undefined", c.level, c.k),
        }
        if c.hit_cap {
            println!("anomaly autocorr_cap {} {}", c.level, c.k);
            any_anom = true;
        }
    }
    if r.q_above > 0 {
        println!("anomaly q_above_one {}", r.q_above);
        any_anom = true;
    }
    if r.z_out > 0 {
        println!("anomaly z_out_of_range {}", r.z_out);
        any_anom = true;
    }
    if !any_anom {
        println!("anomalies none");
    }
}

fn class_of(alpha: f64, err: f64) -> &'static str {
    if alpha - 3.0 * err > 1.0 {
        "FALLING"
    } else if alpha + 3.0 * err < 1.0 {
        "LEVEL"
    } else {
        "UNDECIDED"
    }
}

fn print_group(name: &str, runs: &[Reduced]) {
    println!("group_label {name}");
    for r in runs {
        print_run(r);
    }
    let mut order: Vec<usize> = (0..runs.len()).collect();
    order.sort_by(|&a, &b| {
        let ra = &runs[a];
        let rb = &runs[b];
        (&ra.loaded_group, ra.beta_bits, ra.n_side, ra.window, &ra.path).cmp(&(
            &rb.loaded_group,
            rb.beta_bits,
            rb.n_side,
            rb.window,
            &rb.path,
        ))
    });
    let mut pair_count = 0usize;
    let mut i = 0;
    while i < order.len() {
        let mut j = i + 1;
        while j < order.len() {
            let a = &runs[order[i]];
            let b = &runs[order[j]];
            if a.loaded_group != b.loaded_group || a.beta_bits != b.beta_bits || a.n_side != b.n_side
            {
                break;
            }
            j += 1;
        }
        let subset = &order[i..j];
        let head = &runs[subset[0]];
        println!(
            "subset group={} beta={} n={} runs={}",
            head.loaded_group,
            head.beta_token,
            head.n_side,
            subset.len()
        );
        let mut windows = Vec::new();
        for &ix in subset {
            windows.push(runs[ix].window);
        }
        windows.sort_unstable();
        windows.dedup();
        for w in windows {
            let n_same = subset.iter().filter(|&&ix| runs[ix].window == w).count();
            if n_same > 1 {
                println!(
                    "anomaly duplicate_window group={} beta={} n={} window={w}",
                    head.loaded_group, head.beta_token, head.n_side
                );
            }
        }
        let mut local_pairs = 0usize;
        for &i1 in subset {
            for &i2 in subset {
                if runs[i2].window != 2 * runs[i1].window {
                    continue;
                }
                let r1 = &runs[i1];
                let r2 = &runs[i2];
                let alpha = -(r2.ln_r - r1.ln_r) / std::f64::consts::LN_2;
                let alpha_err = (r1.ln_r_err * r1.ln_r_err + r2.ln_r_err * r2.ln_r_err).sqrt()
                    / std::f64::consts::LN_2;
                let class = class_of(alpha, alpha_err);
                println!(
                    "pair J1={}/{} J2={}/{} file1={} file2={} ln_R1={} ln_R2={} alpha={} alpha_err={} class={class}",
                    r1.j_num,
                    r1.j_den,
                    r2.j_num,
                    r2.j_den,
                    r1.path,
                    r2.path,
                    fmt_f(r1.ln_r),
                    fmt_f(r2.ln_r),
                    fmt_f(alpha),
                    fmt_f(alpha_err)
                );
                println!(
                    "verdict J1={}/{} J2={}/{} {class}",
                    r1.j_num, r1.j_den, r2.j_num, r2.j_den
                );
                local_pairs += 1;
                pair_count += 1;
            }
        }
        println!("subset_pairs {local_pairs}");
        i = j;
    }
    println!("group_pairs {pair_count}");
}

fn main() {
    let mut args: Vec<String> = env::args().skip(1).collect();
    if args.is_empty() {
        usage();
        process::exit(2);
    }
    // The addendum recognizes the flag only when it is the first argument.
    let without_center = args[0] == "--without-center";
    if without_center {
        args.remove(0);
        if args.is_empty() {
            usage();
            process::exit(2);
        }
    }
    if args[0] == "--group" {
        if args.len() < 3 {
            usage();
            process::exit(2);
        }
        let name = &args[1];
        let mut runs = Vec::new();
        for path in &args[2..] {
            match reduce_path(path, without_center) {
                Ok(r) => runs.push(r),
                Err(e) => fail(&e),
            }
        }
        print_group(name, &runs);
        return;
    }
    if args[0] == "--final" {
        eprintln!("error: the brief's verdict is the class of each window pair inside one (group, beta, n); --group reports that, and no further all-group verdict is defined");
        process::exit(2);
    }
    if args.len() != 1 || args[0].starts_with("--") {
        usage();
        process::exit(2);
    }
    match reduce_path(&args[0], without_center) {
        Ok(r) => print_run(&r),
        Err(e) => fail(&e),
    }
}

