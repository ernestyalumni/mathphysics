//! Class enumeration and orbit factors, the integrity-checking stream reader, and the pooled statistics of N28.
use crate::num::*;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};

pub const NPAIR: usize = 10;
pub const NT: usize = 5; // delays t = 0..4 kept
pub const AW: usize = NPAIR * NT; // 50 values per A channel
pub const GW: usize = 4;

/// Index of the pair (i, j), i <= j, in the order of the file: (0,0),(0,1),(0,2),(0,3),(1,1),...
pub fn pair_index(i: usize, j: usize) -> usize {
    let (i, j) = if i <= j { (i, j) } else { (j, i) };
    let mut p = 0;
    for a in 0..i {
        p += 4 - a;
    }
    p + (j - i)
}

/// Classes of momenta in `dims` dimensions by the sorted tuple of folded coordinates min(k, L-k).
/// Returns the map key -> number of momenta (enumerated by brute force over (Z/L)^dims).
pub fn folded_classes(l: usize, dims: usize) -> BTreeMap<Vec<usize>, u64> {
    let mut m: BTreeMap<Vec<usize>, u64> = BTreeMap::new();
    let n = l.pow(dims as u32);
    for idx in 0..n {
        let mut key = Vec::new();
        let mut r = idx;
        for _ in 0..dims {
            let c = r % l;
            r /= l;
            key.push(c.min(l - c));
        }
        key.sort_unstable();
        *m.entry(key).or_insert(0) += 1;
    }
    m
}

/// All distinct momenta of the signed-permutation orbit of the folded tuple in (Z/L)^3.
pub fn g_orbit(l: usize, key: &[usize]) -> Vec<[usize; 3]> {
    let perms = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
    let mut set: BTreeSet<[usize; 3]> = BTreeSet::new();
    for p in perms.iter() {
        for s in 0..8u32 {
            let mut k = [0usize; 3];
            for i in 0..3 {
                let c = key[p[i]];
                k[i] = if (s >> i) & 1 == 1 { (l - c) % l } else { c };
            }
            set.insert(k);
        }
    }
    set.into_iter().collect()
}

/// Representative of the N28c quotient: min of sort(k) and sort(-k mod L), coordinates in 0..L-1.
pub fn g_rep(l: usize, k: &[usize; 3]) -> [usize; 3] {
    let mut a = *k;
    a.sort_unstable();
    let mut b = [(l - k[0]) % l, (l - k[1]) % l, (l - k[2]) % l];
    b.sort_unstable();
    if a <= b {
        a
    } else {
        b
    }
}

/// (orbit size, number b of representatives, a, f = a*b) for a nonrest G class.
pub fn g_factor(l: usize, key: &[usize]) -> (usize, usize, usize, usize) {
    let orbit = g_orbit(l, key);
    let reps: BTreeSet<[usize; 3]> = orbit.iter().map(|k| g_rep(l, k)).collect();
    let self_conj = orbit.iter().all(|k| k.iter().all(|&c| c == 0 || 2 * c == l));
    let a = if self_conj { 1 } else { 2 };
    (orbit.len(), reps.len(), a, a * reps.len())
}

pub fn p_factor(l: usize, key: &[usize]) -> usize {
    if key.iter().all(|&c| c == 0 || 2 * c == l) {
        1
    } else {
        2
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Stream reading

pub struct Expect {
    pub l: usize,
    pub t: usize,
    pub beta: f64,
    pub seed: u64,
    pub sha: Option<String>,
}

pub struct Stream {
    pub seed: u64,
    pub bin: usize,
    pub nb: usize,
    pub meas_requested: usize,
    pub g_keys: Vec<Vec<usize>>,
    pub g_mult: Vec<u64>,
    pub p_keys: Vec<Vec<usize>>,
    pub p_mult: Vec<u64>,
    pub has_e: bool,
    /// channels: G classes, then P classes, then E (if declared), then GB; each bins * w values
    pub data: Vec<Vec<f64>>,
}

impl Stream {
    pub fn nchan(&self) -> usize {
        self.g_keys.len() + self.p_keys.len() + if self.has_e { 1 } else { 0 } + 1
    }
    pub fn width(&self, chan: usize) -> usize {
        if chan + 1 == self.nchan() {
            GW
        } else {
            AW
        }
    }
}

pub fn sha256_file(path: &str) -> Result<String, String> {
    let mut f = File::open(path).map_err(|e| format!("open: {e}"))?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = f.read(&mut buf).map_err(|e| format!("read: {e}"))?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(h.finish_hex())
}

fn kv<'a>(tokens: &'a [&str], key: &str) -> Option<&'a str> {
    for t in tokens {
        if let Some(rest) = t.strip_prefix(key) {
            if let Some(v) = rest.strip_prefix('=') {
                return Some(v);
            }
        }
    }
    None
}

/// Reads and validates one stream. Every failure is an Err with a description (integrity gate).
pub fn load_stream(path: &str, ex: &Expect) -> Result<Stream, String> {
    if let Some(want) = &ex.sha {
        let got = sha256_file(path)?;
        if &got != want {
            return Err(format!("SHA-256 mismatch: expected {want}, computed {got}"));
        }
    }
    let f = File::open(path).map_err(|e| format!("open: {e}"))?;
    let mut rd = BufReader::with_capacity(1 << 20, f);
    let mut line = String::new();
    let mut lineno = 0usize;
    macro_rules! next_line {
        () => {{
            line.clear();
            let n = rd.read_line(&mut line).map_err(|e| format!("read: {e}"))?;
            lineno += 1;
            if n > 0 && !line.ends_with('\n') {
                return Err(format!("line {lineno}: file ends with a partial row (no newline)"));
            }
            n
        }};
    }
    // header line
    if next_line!() == 0 {
        return Err("empty file".into());
    }
    let first = line.trim_end_matches('\n').to_string();
    let toks: Vec<&str> = first.split_whitespace().collect();
    if toks.len() < 3 || toks[0] != "#" || toks[1] != "dispersion_scan" {
        return Err("first line is not a dispersion_scan header".into());
    }
    let tk = &toks[2..];
    let get = |k: &str| -> Result<&str, String> { kv(tk, k).ok_or_else(|| format!("header lacks {k}")) };
    let l: usize = get("L")?.parse().map_err(|_| "bad L")?;
    let t: usize = get("T")?.parse().map_err(|_| "bad T")?;
    let beta: f64 = get("beta")?.parse().map_err(|_| "bad beta")?;
    let seed: u64 = get("seed")?.parse().map_err(|_| "bad seed")?;
    let bin: usize = get("bin")?.parse().map_err(|_| "bad bin")?;
    let meas: usize = get("meas")?.parse().map_err(|_| "bad meas")?;
    let tmax: usize = get("tmax")?.parse().map_err(|_| "bad tmax")?;
    let levels = get("levels")?;
    if l != ex.l || t != ex.t || beta != ex.beta || seed != ex.seed {
        return Err(format!("header mismatch with manifest: L={l} T={t} beta={beta} seed={seed}"));
    }
    if tmax != t / 2 || levels != "0,4,8,16" || bin == 0 || t < 8 {
        return Err("header tmax/levels/bin inconsistent".into());
    }
    // class lines
    let gref = folded_classes(l, 3);
    let pref = folded_classes(l, 2);
    let mut g_keys: Vec<Vec<usize>> = Vec::new();
    let mut g_mult: Vec<u64> = Vec::new();
    let mut p_keys: Vec<Vec<usize>> = Vec::new();
    let mut p_mult: Vec<u64> = Vec::new();
    let mut has_e = false;
    let mut pending: Option<String> = None;
    loop {
        let n = next_line!();
        if n == 0 {
            break;
        }
        if !line.starts_with('#') {
            pending = Some(line.clone());
            break;
        }
        let tt: Vec<&str> = line.split_whitespace().collect();
        match tt.get(1).copied() {
            Some("G") => {
                if tt.len() != 7 {
                    return Err(format!("line {lineno}: bad G class line"));
                }
                let c: usize = tt[2].parse().map_err(|_| "bad class index")?;
                let key: Vec<usize> = tt[3..6].iter().map(|x| x.parse::<usize>().map_err(|_| "bad key")).collect::<Result<_, _>>()?;
                let m: u64 = tt[6].parse().map_err(|_| "bad mult")?;
                if c != g_keys.len() || !(key[0] <= key[1] && key[1] <= key[2]) || key[2] > l / 2 {
                    return Err(format!("line {lineno}: G class index/key invalid"));
                }
                if gref.get(&key).copied() != Some(m) {
                    return Err(format!("line {lineno}: G multiplicity {m} disagrees with the independent enumeration"));
                }
                g_keys.push(key);
                g_mult.push(m);
            }
            Some("P") => {
                if tt.len() != 6 {
                    return Err(format!("line {lineno}: bad P class line"));
                }
                let c: usize = tt[2].parse().map_err(|_| "bad class index")?;
                let key: Vec<usize> = tt[3..5].iter().map(|x| x.parse::<usize>().map_err(|_| "bad key")).collect::<Result<_, _>>()?;
                let m: u64 = tt[5].parse().map_err(|_| "bad mult")?;
                if c != p_keys.len() || !(key[0] <= key[1]) || key[1] > l / 2 {
                    return Err(format!("line {lineno}: P class index/key invalid"));
                }
                if pref.get(&key).copied() != Some(m) {
                    return Err(format!("line {lineno}: P multiplicity {m} disagrees with the independent enumeration"));
                }
                p_keys.push(key);
                p_mult.push(m);
            }
            Some("E") => {
                if tt.len() != 4 || tt[2] != "0" || tt[3] != "2" {
                    return Err(format!("line {lineno}: bad E class line"));
                }
                has_e = true;
            }
            _ => return Err(format!("line {lineno}: unknown header line")),
        }
    }
    if g_keys.len() != gref.len() || p_keys.len() != pref.len() {
        return Err(format!("class lists incomplete: G {} of {}, P {} of {}", g_keys.len(), gref.len(), p_keys.len(), pref.len()));
    }
    let uniq_g: BTreeSet<&Vec<usize>> = g_keys.iter().collect();
    let uniq_p: BTreeSet<&Vec<usize>> = p_keys.iter().collect();
    if uniq_g.len() != g_keys.len() || uniq_p.len() != p_keys.len() {
        return Err("duplicate class keys".into());
    }
    let mut st = Stream { seed, bin, nb: 0, meas_requested: meas, g_keys, g_mult, p_keys, p_mult, has_e, data: Vec::new() };
    let nch = st.nchan();
    for c in 0..nch {
        let w = st.width(c);
        st.data.push(Vec::with_capacity(w * 400));
    }
    // expected record sequence of every block
    let mut seq: Vec<(char, usize)> = Vec::new();
    for c in 0..st.g_keys.len() {
        seq.push(('G', c));
    }
    for c in 0..st.p_keys.len() {
        seq.push(('P', c));
    }
    if st.has_e {
        seq.push(('E', 0));
    }
    seq.push(('B', 0)); // GB
    let ng = st.g_keys.len();
    let np = st.p_keys.len();
    let rowlen = NPAIR * (tmax + 1);
    let mut block: Vec<Vec<f64>> = (0..nch).map(|c| vec![0.0; st.width(c)]).collect();
    let mut pos = 0usize;
    let mut cur_bin = 0usize;
    let mut have = pending.is_some();
    loop {
        if have {
            have = false;
        } else {
            let n = next_line!();
            if n == 0 {
                break;
            }
        }
        let cur = match pending.take() {
            Some(s) => s,
            None => line.clone(),
        };
        let row = cur.trim_end_matches('\n');
        if row.starts_with('#') {
            return Err(format!("line {lineno}: comment line inside the data"));
        }
        let mut it = row.split('\t');
        let kind = it.next().unwrap_or("");
        let b: usize = it.next().and_then(|x| x.parse().ok()).ok_or_else(|| format!("line {lineno}: bad bin field"))?;
        let c: usize = it.next().and_then(|x| x.parse().ok()).ok_or_else(|| format!("line {lineno}: bad class field"))?;
        let cnt: usize = it.next().and_then(|x| x.parse().ok()).ok_or_else(|| format!("line {lineno}: bad count field"))?;
        let (ek, ec) = seq[pos];
        let want_kind = match ek {
            'B' => "GB",
            'G' => "G",
            'P' => "P",
            _ => "E",
        };
        if kind != want_kind || c != ec || b != cur_bin {
            return Err(format!("line {lineno}: unexpected record {kind} bin {b} class {c}; expected {want_kind} bin {cur_bin} class {ec} (missing, duplicated or reordered record)"));
        }
        if cnt != bin {
            return Err(format!("line {lineno}: measurement count {cnt} differs from the header bin size {bin}"));
        }
        let chan = match ek {
            'G' => ec,
            'P' => ng + ec,
            'E' => ng + np,
            _ => nch - 1,
        };
        let vals: Vec<&str> = it.collect();
        if ek == 'B' {
            if vals.len() != GW {
                return Err(format!("line {lineno}: GB row has {} values, expected {GW}", vals.len()));
            }
            for (i, s) in vals.iter().enumerate() {
                let x: f64 = s.parse().map_err(|_| format!("line {lineno}: unparsable number"))?;
                if !x.is_finite() {
                    return Err(format!("line {lineno}: non-finite value"));
                }
                block[chan][i] = x;
            }
        } else {
            if vals.len() != rowlen {
                return Err(format!("line {lineno}: {} values, expected {rowlen}", vals.len()));
            }
            let mut parsed = vec![0.0f64; rowlen];
            for (i, s) in vals.iter().enumerate() {
                let x: f64 = s.parse().map_err(|_| format!("line {lineno}: unparsable number"))?;
                if !x.is_finite() {
                    return Err(format!("line {lineno}: non-finite value"));
                }
                parsed[i] = x;
            }
            for p in 0..NPAIR {
                for tt in 0..NT {
                    block[chan][p * NT + tt] = parsed[p * (tmax + 1) + tt];
                }
            }
        }
        pos += 1;
        if pos == seq.len() {
            for c in 0..nch {
                let w = block[c].len();
                st.data[c].extend_from_slice(&block[c][..w]);
            }
            st.nb += 1;
            cur_bin += 1;
            pos = 0;
        }
    }
    if pos != 0 {
        return Err(format!("file ends inside bin {cur_bin} after {pos} of {} records; {} complete bins precede it (partial final bin)", seq.len(), st.nb));
    }
    if st.nb == 0 {
        return Err("no complete bin".into());
    }
    Ok(st)
}

// ---------------------------------------------------------------------------------------------------------------
// Statistics

pub fn neumaier(xs: &[f64]) -> f64 {
    let mut sum = 0.0f64;
    let mut c = 0.0f64;
    for &x in xs {
        let t = sum + x;
        if sum.abs() >= x.abs() {
            c += (sum - t) + x;
        } else {
            c += (x - t) + sum;
        }
        sum = t;
    }
    sum + c
}

/// Largest B in {1,2,4,8,16} with at least two groups of B bins.
pub fn choose_block(nb: usize) -> usize {
    for &b in [16usize, 8, 4, 2, 1].iter() {
        if nb >= 2 * b {
            return b;
        }
    }
    1
}

pub struct StreamStat {
    pub seed: u64,
    pub nb: usize,
    pub bj: usize,
    pub nr: usize,
    pub count: usize,
    pub mean: Vec<Vec<f64>>, // [chan][value]
    pub var: Vec<Vec<f64>>,  // maximum over the dividing group sizes of the variance of the mean
    pub argb: Vec<Vec<usize>>,
}

pub fn stream_stat(s: &Stream) -> Result<StreamStat, String> {
    if s.nb < 8 {
        return Err(format!("only {} complete bins (need at least 8)", s.nb));
    }
    let bj = choose_block(s.nb);
    let nr = s.nb / bj * bj;
    let nch = s.nchan();
    let mut mean = Vec::new();
    let mut var = Vec::new();
    let mut argb = Vec::new();
    for c in 0..nch {
        let w = s.width(c);
        let mut mc = vec![0.0; w];
        let mut vc = vec![0.0; w];
        let mut ac = vec![1usize; w];
        for v in 0..w {
            let series: Vec<f64> = (0..nr).map(|b| s.data[c][b * w + v] / s.bin as f64).collect();
            let mu = neumaier(&series) / nr as f64;
            mc[v] = mu;
            let mut vmax = -1.0f64;
            let mut barg = 1usize;
            let mut bsz = 1usize;
            while bsz <= bj {
                let ng = nr / bsz;
                let gm: Vec<f64> = (0..ng).map(|g| neumaier(&series[g * bsz..(g + 1) * bsz]) / bsz as f64).collect();
                let m2 = neumaier(&gm) / ng as f64;
                let dev: Vec<f64> = gm.iter().map(|x| (x - m2) * (x - m2)).collect();
                let sv = neumaier(&dev) / (ng as f64 - 1.0);
                let vm = sv / ng as f64;
                if vm > vmax {
                    vmax = vm;
                    barg = bsz;
                }
                bsz *= 2;
            }
            vc[v] = vmax;
            ac[v] = barg;
        }
        mean.push(mc);
        var.push(vc);
        argb.push(ac);
    }
    Ok(StreamStat { seed: s.seed, nb: s.nb, bj, nr, count: s.bin, mean, var, argb })
}

/// Pooled mean and empirical standard error of N28 for every channel and value.
pub fn pool(ss: &[StreamStat]) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let k = ss.len();
    let tot: f64 = ss.iter().map(|s| (s.nr * s.count) as f64).sum();
    let w: Vec<f64> = ss.iter().map(|s| (s.nr * s.count) as f64 / tot).collect();
    let nch = ss[0].mean.len();
    let mut pm = Vec::new();
    let mut se = Vec::new();
    for c in 0..nch {
        let width = ss[0].mean[c].len();
        let mut mc = vec![0.0; width];
        let mut sc = vec![0.0; width];
        for v in 0..width {
            let terms: Vec<f64> = (0..k).map(|j| w[j] * ss[j].mean[c][v]).collect();
            let pooled = neumaier(&terms);
            let within: f64 = (0..k).map(|j| w[j] * w[j] * ss[j].var[c][v]).sum();
            let between: f64 = k as f64 / (k as f64 - 1.0) * (0..k).map(|j| w[j] * w[j] * (ss[j].mean[c][v] - pooled).powi(2)).sum::<f64>();
            mc[v] = pooled;
            sc[v] = within.max(between).sqrt();
        }
        pm.push(mc);
        se.push(sc);
    }
    (pm, se)
}

/// Outward rational interval, in units of 1e-14, with one extra unit of padding on each side.
pub fn outward(mean: f64, se: f64, k: f64) -> Iv {
    let lo = mean - k * se;
    let hi = mean + k * se;
    let lo_i = (lo * 1e14).floor() as i128 - 1;
    let hi_i = (hi * 1e14).ceil() as i128 + 1;
    Iv { lo: Q::frac(lo_i, 100_000_000_000_000), hi: Q::frac(hi_i, 100_000_000_000_000) }
}

// ---------------------------------------------------------------------------------------------------------------
// Real generalized eigenvector for the GEVP direction (f64), 4x4

pub type M4 = [[f64; 4]; 4];

fn jacobi(mut a: M4) -> ([f64; 4], M4) {
    let mut v = [[0.0; 4]; 4];
    for i in 0..4 {
        v[i][i] = 1.0;
    }
    for _ in 0..100 {
        let mut off = 0.0;
        for i in 0..4 {
            for j in 0..4 {
                if i != j {
                    off += a[i][j] * a[i][j];
                }
            }
        }
        if off < 1e-300 {
            break;
        }
        for p in 0..3 {
            for q in p + 1..4 {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..4 {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..4 {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for k in 0..4 {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    ([a[0][0], a[1][1], a[2][2], a[3][3]], v)
}

/// Eigenvalues (unsorted) of a symmetric 4x4 matrix.
pub fn eigvals(a: M4) -> [f64; 4] {
    jacobi(a).0
}

/// Eigenvector of the largest eigenvalue of C0^{-1} C1; None unless C0 is positive definite.
pub fn gevp_direction(c0: &M4, c1: &M4) -> Option<[f64; 4]> {
    let mut l = [[0.0f64; 4]; 4];
    for i in 0..4 {
        for j in 0..=i {
            let mut s = c0[i][j];
            for k in 0..j {
                s -= l[i][k] * l[j][k];
            }
            if i == j {
                if !(s > 0.0) {
                    return None;
                }
                l[i][i] = s.sqrt();
            } else {
                l[i][j] = s / l[j][j];
            }
        }
    }
    let solve = |b: [f64; 4]| -> [f64; 4] {
        let mut x = [0.0; 4];
        for i in 0..4 {
            let mut s = b[i];
            for k in 0..i {
                s -= l[i][k] * x[k];
            }
            x[i] = s / l[i][i];
        }
        x
    };
    // Z = L^-1 C1 (columns)
    let mut z = [[0.0; 4]; 4];
    for j in 0..4 {
        let col = solve([c1[0][j], c1[1][j], c1[2][j], c1[3][j]]);
        for i in 0..4 {
            z[i][j] = col[i];
        }
    }
    // S = L^-1 Z^T
    let mut s = [[0.0; 4]; 4];
    for j in 0..4 {
        let col = solve([z[j][0], z[j][1], z[j][2], z[j][3]]);
        for i in 0..4 {
            s[i][j] = col[i];
        }
    }
    for i in 0..4 {
        for j in 0..i {
            let m = 0.5 * (s[i][j] + s[j][i]);
            s[i][j] = m;
            s[j][i] = m;
        }
    }
    let (ev, vecs) = jacobi(s);
    let mut best = 0;
    for i in 1..4 {
        if ev[i] > ev[best] {
            best = i;
        }
    }
    let w = [vecs[0][best], vecs[1][best], vecs[2][best], vecs[3][best]];
    // v = L^-T w
    let mut v = [0.0; 4];
    for i in (0..4).rev() {
        let mut sacc = w[i];
        for k in i + 1..4 {
            sacc -= l[k][i] * v[k];
        }
        v[i] = sacc / l[i][i];
    }
    if v.iter().all(|x| x.is_finite()) {
        Some(v)
    } else {
        None
    }
}

/// L1 normalize, orient the largest component positive, round at 1e9; returns (integer numerators, denominator).
pub fn round_direction(v: &[f64; 4]) -> Option<([i64; 4], i64)> {
    let l1: f64 = v.iter().map(|x| x.abs()).sum();
    if !(l1 > 0.0) {
        return None;
    }
    let mut big = 0;
    for i in 1..4 {
        if v[i].abs() > v[big].abs() {
            big = i;
        }
    }
    let sgn = if v[big] < 0.0 { -1.0 } else { 1.0 };
    let mut r = [0i64; 4];
    for i in 0..4 {
        r[i] = (sgn * v[i] / l1 * 1e9).round() as i64;
    }
    let d: i64 = r.iter().map(|x| x.abs()).sum();
    if d == 0 {
        None
    } else {
        Some((r, d))
    }
}
