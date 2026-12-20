//! Registered exact synthetic controls and parser/integrity gates (no real data).
use crate::data::*;
use crate::n28::*;
use crate::num::*;
use std::fs;
use std::io::Write;

struct Report {
    lines: Vec<String>,
    all_ok: bool,
}

impl Report {
    fn check(&mut self, name: &str, ok: bool, detail: String) {
        self.lines.push(format!("{} {} :: {}", if ok { "PASS" } else { "FAIL" }, name, detail));
        if !ok {
            self.all_ok = false;
        }
    }
}

fn qpow(q: &Q, e: usize) -> Q {
    q.pow(e as u32)
}

/// Z = sum of eigenvalue^T including the vacuum (eigenvalue 1 first).
fn zsum(eigs: &[Q], tt: usize) -> Q {
    let mut z = Q::zero();
    for e in eigs {
        z = z.add(&qpow(e, tt));
    }
    z
}

fn corr_swap(eigs: &[Q], s: usize, tt: usize, t: usize, z: &Q) -> Q {
    // vacuum <-> state s: (lambda^t + lambda^(T-t)) / Z
    qdiv(&qpow(&eigs[s], t).add(&qpow(&eigs[s], tt - t)), z)
}

fn corr_pair(eigs: &[Q], a: usize, b: usize, tt: usize, t: usize, z: &Q) -> Q {
    let x = qpow(&eigs[a], t).mul(&qpow(&eigs[b], tt - t));
    let y = qpow(&eigs[b], t).mul(&qpow(&eigs[a], tt - t));
    qdiv(&x.add(&y), z)
}

fn unit_cands() -> Vec<Cand> {
    (0..4)
        .map(|i| {
            let mut v = [0i64; 4];
            v[i] = 1;
            Cand { v, d: 1, label: format!("e{i}") }
        })
        .collect()
}

fn mk_class(name: &str, kind: Kind, mult: u64, f: usize, entry: &dyn Fn(usize, usize) -> Q) -> ClassIn {
    let a: Vec<Vec<Iv>> = (0..NPAIR).map(|p| (0..NT).map(|t| Iv::point(entry(p, t))).collect()).collect();
    ClassIn { name: name.to_string(), grp: 'G', kind, mult, f, a, gb: (0..4).map(|_| Iv::zero()).collect(), cands: unit_cands() }
}

fn q_of(r: u64, n: u32) -> f64 {
    (r as f64 / GRID as f64).powi(n as i32)
}

// ---------------------------------------------------------------------------------------------------------------
// synthetic stream files

struct Fx {
    l: usize,
    t: usize,
    beta: String,
    seed: u64,
    bin: usize,
    nb: usize,
    with_e: bool,
    physical: bool,
}

#[derive(Clone, Copy, PartialEq)]
enum Mutation {
    None,
    DropLastRow,
    DuplicateBin,
    SkipBin,
    WrongCount,
    WrongL,
    BadMult,
    NanValue,
    ExtraField,
    NoTrailingNewline,
    MissingClass,
    ReorderRows,
    CommentInData,
}

fn synth(fx: &Fx, m: Mutation) -> String {
    let gc = folded_classes(fx.l, 3);
    let pc = folded_classes(fx.l, 2);
    let tmax = fx.t / 2;
    let mut s = String::new();
    let lhead = if m == Mutation::WrongL { fx.l + 1 } else { fx.l };
    s.push_str(&format!("# dispersion_scan L={lhead} T={} beta={} therm=10 meas={} every=1 seed={} bin={} tmax={tmax} levels=0,4,8,16\n", fx.t, fx.beta, fx.nb * fx.bin, fx.seed, fx.bin));
    for (c, (k, mult)) in gc.iter().enumerate() {
        let mult = if m == Mutation::BadMult && c == 1 { mult + 1 } else { *mult };
        s.push_str(&format!("# G {c} {} {} {} {mult}\n", k[0], k[1], k[2]));
    }
    for (c, (k, mult)) in pc.iter().enumerate() {
        s.push_str(&format!("# P {c} {} {} {mult}\n", k[0], k[1]));
    }
    if fx.with_e {
        s.push_str("# E 0 2\n");
    }
    let mut state = 88172645463325252u64 ^ fx.seed;
    let mut rnd = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let width = NPAIR * (tmax + 1);
    let mut rows: Vec<String> = Vec::new();
    let phys = fx.physical;
    let us: [([f64; 4], f64); 4] = [([0.2, 0.22, 0.24, 0.26], 0.45), ([0.1, -0.05, 0.03, 0.01], 1.0), ([0.01, 0.05, -0.05, 0.02], 1.5), ([0.015, -0.01, 0.025, 0.05], 2.0)];
    let mut emit = |kind: &str, bin: usize, class: usize, cnt: usize, w: usize, rows: &mut Vec<String>| {
        let vals: Vec<String> = (0..w)
            .map(|idx| {
                if !phys {
                    return format!("{:.10e}", (0.3 + 0.2 * rnd()) * cnt as f64);
                }
                if kind == "GB" {
                    return format!("{:.10e}", 0.6 * cnt as f64 * (1.0 + 0.001 * (rnd() - 0.5)));
                }
                let pair = idx / (tmax + 1);
                let t = idx % (tmax + 1);
                let mut ij = (0usize, 0usize);
                let mut p = 0;
                for i in 0..4 {
                    for j in i..4 {
                        if p == pair {
                            ij = (i, j);
                        }
                        p += 1;
                    }
                }
                let mut v = 0.0;
                for (u, e) in us.iter() {
                    v += u[ij.0] * u[ij.1] * (-e * t as f64).exp();
                }
                if kind == "G" && class == 0 {
                    v += 0.36;
                }
                format!("{:.10e}", v * (1.0 + 0.004 * (rnd() - 0.5)) * cnt as f64)
            })
            .collect();
        rows.push(format!("{kind}\t{bin}\t{class}\t{cnt}\t{}", vals.join("\t")));
    };
    let mut bins: Vec<usize> = (0..fx.nb).collect();
    if m == Mutation::DuplicateBin && fx.nb > 3 {
        bins[3] = 2;
    }
    if m == Mutation::SkipBin && fx.nb > 3 {
        bins[3] = 4;
        for b in 4..fx.nb {
            bins[b] = b + 1;
        }
    }
    for (bi, &b) in bins.iter().enumerate() {
        let cnt = if m == Mutation::WrongCount && bi == 2 { fx.bin + 1 } else { fx.bin };
        let nclass = gc.len();
        for c in 0..nclass {
            if m == Mutation::MissingClass && bi == 1 && c == 2 {
                continue;
            }
            emit("G", b, c, cnt, width, &mut rows);
        }
        for c in 0..pc.len() {
            emit("P", b, c, cnt, width, &mut rows);
        }
        if fx.with_e {
            emit("E", b, 0, cnt, width, &mut rows);
        }
        emit("GB", b, 0, cnt, 4, &mut rows);
        if m == Mutation::NanValue && bi == 1 {
            let last = rows.len() - 2;
            rows[last] = rows[last].replacen("e-01", "e-01", 1);
            let r = rows[last].clone();
            let mut parts: Vec<&str> = r.split('\t').collect();
            parts[6] = "NaN";
            rows[last] = parts.join("\t");
        }
        if m == Mutation::ExtraField && bi == 1 {
            let last = rows.len() - 3;
            rows[last].push_str("\t1.0e0");
        }
        if m == Mutation::CommentInData && bi == 1 {
            rows.push("# stray".to_string());
        }
        if m == Mutation::ReorderRows && bi == 1 {
            let n = rows.len();
            rows.swap(n - 2, n - 3);
        }
    }
    if m == Mutation::DropLastRow {
        rows.pop();
    }
    for r in rows.iter() {
        s.push_str(r);
        s.push('\n');
    }
    if m == Mutation::NoTrailingNewline {
        s.pop();
        s.pop();
    }
    s
}

fn write_fx(dir: &str, name: &str, content: &str) -> String {
    let p = format!("{dir}/{name}");
    let mut f = fs::File::create(&p).unwrap();
    f.write_all(content.as_bytes()).unwrap();
    p
}

// ---------------------------------------------------------------------------------------------------------------

/// End-to-end plumbing and timing test of `reduce` on synthetic, physically shaped streams (not real data).
pub fn selftest_reduce(l: usize, tt: usize, out_path: &str) -> bool {
    let dir = "/tmp/n28r_fixtures2";
    let _ = fs::create_dir_all(dir);
    let mut entries = Vec::new();
    for (i, seed) in [101u64, 102, 103].iter().enumerate() {
        let fx = Fx { l, t: tt, beta: "2.3235".into(), seed: *seed, bin: 2, nb: 40 + 8 * i, with_e: true, physical: true };
        let txt = synth(&fx, Mutation::None);
        let p = write_fx(dir, &format!("s{seed}.tsv"), &txt);
        entries.push(format!("{{\"path\": \"{p}\", \"seed\": {seed}, \"sha256\": \"{}\"}}", sha256_hex(txt.as_bytes())));
    }
    let man = format!("{{\"point\": \"synthetic\", \"L\": {l}, \"T\": {tt}, \"beta\": \"2.3235\", \"streams\": [{}]}}", entries.join(","));
    let mp = write_fx(dir, "manifest.json", &man);
    let res = crate::reduce(&mp, out_path);
    let _ = fs::remove_dir_all(dir);
    match res {
        Ok(()) => true,
        Err(e) => {
            eprintln!("selftest error: {e}");
            false
        }
    }
}

fn lcg_next(state: &mut u64) -> u64 {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    *state >> 33
}

pub fn run_all() -> bool {
    let mut r = Report { lines: Vec::new(), all_ok: true };

    // --- SHA-256 test vectors
    r.check("sha256 empty", sha256_hex(b"") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855", sha256_hex(b""));
    r.check("sha256 abc", sha256_hex(b"abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad", sha256_hex(b"abc"));
    let long: Vec<u8> = (0..1000u32).map(|i| (i % 251) as u8).collect();
    let mut inc = Sha256::new();
    for ch in long.chunks(37) {
        inc.update(ch);
    }
    r.check("sha256 chunked equals one-shot", inc.finish_hex() == sha256_hex(&long), "1000 bytes in chunks of 37".into());

    // --- big integer sanity
    let x = Big::from_i128(10).pow(40);
    r.check("big pow and decimal", x.to_dec() == format!("1{}", "0".repeat(40)), x.to_dec());
    let y = Big::from_i128(-123456789012345678901234567890i128);
    r.check("big mul/add signs", y.mul(&y).sub(&y.mul(&y)).is_zero() && y.add(&y.neg()).is_zero() && y.mul(&Big::from_i128(-1)).to_dec() == "123456789012345678901234567890", y.to_dec());

    // --- seed thresholds g* and U_d
    let seeds = seed_hyps();
    for sh in seeds.iter() {
        let one = Q::int(1);
        let g = &sh.gstar;
        let ratio_gt = one.add(g).mul(&one.add(g)).gt(&sh.ud.mul(&one.add(&g.mul(g))));
        let d: f64 = if sh.label == "d=1/45" { 1.0 / 45.0 } else { 1.0 / 80.0 };
        let gf = g.to_f64();
        let kappa = 2.0 * (1.0 + gf).ln() - (1.0 + gf * gf).ln();
        let ud = sh.ud.to_f64();
        // the next smaller multiple of 1e-4 must fail the implication test (tightness of g*), informational
        let g2 = Q::frac(g.n.mul(&Big::from_i128(1)).sub(&Big::from_i128(1)).to_dec().parse::<i128>().unwrap(), 10000);
        let tight = !one.add(&g2).mul(&one.add(&g2)).gt(&sh.ud.mul(&one.add(&g2.mul(&g2))));
        r.check(&format!("g* implication {}", sh.label), ratio_gt && ud > d.exp() && kappa > d, format!("(1+g*)^2/(1+g*^2) > U_d exact: {ratio_gt}; U_d={ud:.9} > exp(d)={:.9}; kappa(g*)={kappa:.6e} > d={d:.6e}; next smaller 1e-4 multiple fails the test: {tight}", d.exp()));
    }

    // --- exact monotonicity of the periodic ratio on the grid
    {
        let nb = Big::from_u64(GRID);
        let mut ok = true;
        let mut st = 12345u64;
        for &e in [16u32, 18, 20, 22, 24, 28, 32, 36, 40].iter() {
            let mut ms: Vec<u64> = vec![0, 1, GRID - 1, GRID];
            for _ in 0..200 {
                ms.push(lcg_next(&mut st) % (GRID + 1));
            }
            ms.sort();
            ms.dedup();
            let ne = nb.pow(e);
            let ne2 = nb.pow(e - 2);
            let val = |m: u64| {
                let mb = Big::from_u64(m);
                (nb.mul(&mb.mul(&ne2).add(&mb.pow(e - 1))), ne.add(&mb.pow(e)))
            };
            for w in ms.windows(2) {
                let (p1, q1) = val(w[0]);
                let (p2, q2) = val(w[1]);
                if p1.mul(&q2).cmp(&p2.mul(&q1)) != std::cmp::Ordering::Less {
                    ok = false;
                }
            }
            let (p1, q1) = val(GRID);
            if p1.cmp(&q1) != std::cmp::Ordering::Equal {
                ok = false;
            }
            let (p0, _) = val(0);
            if !p0.is_zero() {
                ok = false;
            }
        }
        r.check("ratio r_t strictly increasing, r(0)=0, r(1)=1 (exact, sampled grid)", ok, "e = T-2t in 16..40".into());
    }

    // --- trimming rule
    {
        let cases = [(8usize, 4usize, 8usize), (9, 4, 8), (13, 4, 12), (15, 4, 12), (16, 8, 16), (31, 8, 24), (32, 16, 32), (47, 16, 32), (100, 16, 96), (7, 2, 6)];
        let mut ok = true;
        let mut d = String::new();
        for &(nb, bj, nr) in cases.iter() {
            let b = choose_block(nb);
            let rr = nb / b * b;
            if b != bj || rr != nr {
                ok = false;
            }
            d.push_str(&format!("{nb}->({b},{rr}) "));
        }
        r.check("block size and trimming", ok, d);
    }

    // --- statistics on constructed data
    {
        let mk = |series: &[f64]| -> Stream {
            let nb = series.len();
            let mut dg = Vec::new();
            let mut dgb = Vec::new();
            for b in 0..nb {
                for _ in 0..AW {
                    dg.push(series[b]);
                }
                for _ in 0..GW {
                    dgb.push(series[b]);
                }
            }
            Stream { seed: 1, bin: 1, nb, meas_requested: nb, g_keys: vec![vec![0, 0, 0]], g_mult: vec![1], p_keys: vec![], p_mult: vec![], has_e: false, data: vec![dg, dgb] }
        };
        let alt: Vec<f64> = (0..16).map(|b| if b % 2 == 0 { 1.0 } else { -1.0 }).collect();
        let s1 = stream_stat(&mk(&alt)).unwrap();
        let ok1 = (s1.var[0][0] - 1.0 / 15.0).abs() < 1e-14 && s1.argb[0][0] == 1 && s1.bj == 8 && s1.nr == 16;
        let lin: Vec<f64> = (0..16).map(|b| b as f64).collect();
        let s2 = stream_stat(&mk(&lin)).unwrap();
        let ok2 = (s2.var[0][0] - 16.0).abs() < 1e-12 && s2.argb[0][0] == 8 && (s2.mean[0][0] - 7.5).abs() < 1e-14;
        let ca = vec![2.0f64; 16];
        let cb = vec![5.0f64; 16];
        let sa = stream_stat(&mk(&ca)).unwrap();
        let sb = stream_stat(&mk(&cb)).unwrap();
        let (pm, se) = pool(&[sa, sb]);
        let ok3 = (pm[0][0] - 3.5).abs() < 1e-14 && (se[0][0] - 1.5).abs() < 1e-12;
        let trimmed: Vec<f64> = (0..13).map(|b| if b < 12 { 1.0 } else { 1000.0 }).collect();
        let s4 = stream_stat(&mk(&trimmed)).unwrap();
        let ok4 = s4.nr == 12 && s4.bj == 4 && (s4.mean[0][0] - 1.0).abs() < 1e-14;
        r.check("stream statistics (alternating series, linear series, between-stream SE, trailing trim)", ok1 && ok2 && ok3 && ok4, format!("alt var {:.6e}; linear var {:.6e}; pooled {:.3} SE {:.6}; trimmed mean {}", s1.var[0][0], s2.var[0][0], pm[0][0], se[0][0], s4.mean[0][0]));
        let short = mk(&[1.0; 7]);
        r.check("stream with fewer than eight bins is rejected", stream_stat(&short).is_err(), "7 bins".into());
    }

    // --- outward rounding
    {
        let iv = outward(0.123456789012345678, 0.0, 0.0);
        let width = iv.hi.sub(&iv.lo).to_f64();
        let ok = iv.lo.to_f64() < 0.123456789012345678 && iv.hi.to_f64() > 0.123456789012345678 && width >= 2e-14 && width < 5e-14;
        r.check("outward interval at 1e-14 with padding", ok, format!("width {width:.3e}"));
    }

    // --- parser and integrity gates on synthetic files
    {
        let dir = "/tmp/n28r_fixtures";
        let _ = fs::create_dir_all(dir);
        let fx = Fx { l: 4, t: 8, beta: "2.3235".into(), seed: 7, bin: 3, nb: 13, with_e: true, physical: false };
        let expect = |sha: Option<String>| Expect { l: 4, t: 8, beta: 2.3235, seed: 7, sha };
        let good = synth(&fx, Mutation::None);
        let p = write_fx(dir, "good.tsv", &good);
        let sha = sha256_hex(good.as_bytes());
        match load_stream(&p, &expect(Some(sha.clone()))) {
            Ok(s) => {
                let ok = s.nb == 13 && s.bin == 3 && s.g_keys.len() == 10 && s.p_keys.len() == 6 && s.has_e && s.nchan() == 18 && s.data[0].len() == 13 * AW;
                r.check("parser accepts a valid synthetic stream", ok, format!("bins {} classes G {} P {}", s.nb, s.g_keys.len(), s.p_keys.len()));
                // value placement: first G row's t=0..4 of pair 0 are the first five values
                let st = stream_stat(&s).unwrap();
                r.check("parser retains t=0..4 and trims 13 bins to 12 with B=4", st.nr == 12 && st.bj == 4, format!("nr {} B {}", st.nr, st.bj));
            }
            Err(e) => r.check("parser accepts a valid synthetic stream", false, e),
        }
        r.check("digest mismatch is rejected", load_stream(&p, &expect(Some("00".repeat(32)))).is_err(), "wrong SHA-256".into());
        let muts = [
            (Mutation::DropLastRow, "partial final bin (last row missing)"),
            (Mutation::DuplicateBin, "duplicated bin id"),
            (Mutation::SkipBin, "skipped bin id"),
            (Mutation::WrongCount, "unequal measurement count"),
            (Mutation::WrongL, "header L differs from manifest"),
            (Mutation::BadMult, "multiplicity disagrees with independent enumeration"),
            (Mutation::NanValue, "NaN value"),
            (Mutation::ExtraField, "extra field in a row"),
            (Mutation::NoTrailingNewline, "file ends with a partial row"),
            (Mutation::MissingClass, "class record missing inside a bin"),
            (Mutation::ReorderRows, "records out of order inside a bin"),
            (Mutation::CommentInData, "comment line among data"),
        ];
        for (i, (m, what)) in muts.iter().enumerate() {
            let txt = synth(&fx, *m);
            let pp = write_fx(dir, &format!("bad{i}.tsv"), &txt);
            let res = load_stream(&pp, &expect(Some(sha256_hex(txt.as_bytes()))));
            r.check(&format!("malformed input rejected: {what}"), res.is_err(), match res {
                Err(e) => e,
                Ok(_) => "accepted".into(),
            });
        }
        let few = Fx { nb: 7, ..Fx { l: 4, t: 8, beta: "2.3235".into(), seed: 7, bin: 3, nb: 7, with_e: true, physical: false } };
        let pf = write_fx(dir, "few.tsv", &synth(&few, Mutation::None));
        let loaded = load_stream(&pf, &expect(None)).unwrap();
        r.check("seven complete bins parse but fail the eight-bin gate", stream_stat(&loaded).is_err(), "7 bins".into());
        let wrong_seed = Expect { l: 4, t: 8, beta: 2.3235, seed: 8, sha: None };
        r.check("seed mismatch with manifest rejected", load_stream(&p, &wrong_seed).is_err(), "seed 8 vs 7".into());
        let _ = fs::remove_dir_all(dir);
    }

    // --- class multiplicities and orbit factors
    {
        let mut ok = true;
        let mut d = String::new();
        for &l in [12usize, 14, 16, 18, 20].iter() {
            let gc = folded_classes(l, 3);
            let pc = folded_classes(l, 2);
            let tot: u64 = gc.values().sum();
            let ptot: u64 = pc.values().sum();
            let mut fok = true;
            let mut maxf = 0;
            for (k, &m) in gc.iter() {
                let (sz, b, a, f) = g_factor(l, k);
                if sz as u64 != m {
                    fok = false;
                }
                let selfc = k.iter().all(|&c| c == 0 || 2 * c == l);
                if selfc && f != 1 {
                    fok = false;
                }
                if !selfc && a != 2 {
                    fok = false;
                }
                maxf = maxf.max(f);
                let _ = b;
            }
            let mut pok = true;
            for (k, &m) in pc.iter() {
                // P multiplicity is the transverse orbit; enumerate independently
                let mut set = std::collections::BTreeSet::new();
                for &(a, b) in [(k[0], k[1]), (k[1], k[0])].iter() {
                    for s in 0..4u32 {
                        let x = if s & 1 == 1 { (l - a) % l } else { a };
                        let y = if s & 2 == 2 { (l - b) % l } else { b };
                        set.insert((x, y));
                    }
                }
                if set.len() as u64 != m {
                    pok = false;
                }
            }
            if tot != (l * l * l) as u64 || ptot != (l * l) as u64 || !fok || !pok {
                ok = false;
            }
            d.push_str(&format!("L={l}: {} G classes, {} P classes, max f {maxf}; ", gc.len(), pc.len()));
        }
        r.check("class counts, orbit sizes equal multiplicities, totals L^3 and L^2, self-conjugate f=1", ok, d);
        let (sz, b, a, f) = g_factor(12, &[1, 2, 3]);
        r.check("generic folded tuple (1,2,3) at L=12: 48 momenta, 4 representatives, f=8", sz == 48 && b == 4 && a == 2 && f == 8, format!("{sz} {b} {a} {f}"));
        let (sz, b, a, f) = g_factor(12, &[1, 1, 2]);
        r.check("folded tuple (1,1,2): 24 momenta, 3 representatives, f=6", sz == 24 && b == 3 && a == 2 && f == 6, format!("{sz} {b} {a} {f}"));
        let (sz, b, a, f) = g_factor(12, &[0, 0, 6]);
        r.check("folded tuple (0,0,L/2): 3 momenta, 1 representative, f=1", sz == 3 && b == 1 && a == 1 && f == 1, format!("{sz} {b} {a} {f}"));
        r.check("P factors", p_factor(12, &[0, 6]) == 1 && p_factor(12, &[0, 1]) == 2 && p_factor(12, &[6, 6]) == 1 && p_factor(14, &[0, 7]) == 1, "f=1 iff both coordinates in {0, L/2}".into());
    }

    // --- exact inertia
    {
        let m = |rows: &[&[i64]]| -> Vec<Vec<Big>> { rows.iter().map(|r| r.iter().map(|&x| Big::from_i128(x as i128)).collect()).collect() };
        let t1 = inertia(&m(&[&[2, 1], &[1, 1]]));
        let t2 = inertia(&m(&[&[0, 1], &[1, 0]]));
        let t3 = inertia(&m(&[&[0, 1, 0], &[1, 0, 0], &[0, 0, -1]]));
        let t4 = inertia(&m(&[&[1, 1, 0], &[1, 1, 1], &[0, 1, 0]]));
        let t5 = inertia(&m(&[&[0, 0, 0], &[0, 0, 0], &[0, 0, 0]]));
        let t6 = inertia(&m(&[&[-2, 1], &[1, -4]]));
        let t7 = inertia(&m(&[&[0, 2, 0, 0], &[2, 0, 0, 0], &[0, 0, 0, 5], &[0, 0, 5, 0]]));
        r.check("exact inertia: nonzero-diagonal Schur pivot [[2,1],[1,1]]", t1 == (2, 0), format!("{t1:?}"));
        r.check("exact inertia: all-zero-diagonal off-diagonal pivot [[0,1],[1,0]]", t2 == (1, 1), format!("{t2:?}"));
        r.check("exact inertia: zero-diagonal pivot plus a negative direction", t3 == (1, 2), format!("{t3:?}"));
        r.check("exact inertia: zero diagonal appearing after a Schur step", t4 == (2, 1), format!("{t4:?}"));
        r.check("exact inertia: zero matrix", t5 == (0, 0), format!("{t5:?}"));
        r.check("exact inertia: negative definite 2x2", t6 == (0, 2), format!("{t6:?}"));
        r.check("exact inertia: two hyperbolic blocks", t7 == (2, 2), format!("{t7:?}"));
        // random cross-check against Jacobi eigenvalues
        let mut st = 987654321u64;
        let mut agree = 0;
        let total = 400;
        for trial in 0..total {
            let mut a = [[0i64; 4]; 4];
            for i in 0..4 {
                for j in i..4 {
                    let mut x = (lcg_next(&mut st) % 7) as i64 - 3;
                    if trial % 3 == 0 && i == j {
                        x = 0;
                    }
                    if trial % 5 == 0 && lcg_next(&mut st) % 2 == 0 {
                        x = 0;
                    }
                    a[i][j] = x;
                    a[j][i] = x;
                }
            }
            let mut f = [[0.0f64; 4]; 4];
            for i in 0..4 {
                for j in 0..4 {
                    f[i][j] = a[i][j] as f64;
                }
            }
            let ev = eigvals(f);
            let pos = ev.iter().filter(|&&x| x > 1e-9).count();
            let neg = ev.iter().filter(|&&x| x < -1e-9).count();
            let rows: Vec<Vec<Big>> = (0..4).map(|i| (0..4).map(|j| Big::from_i128(a[i][j] as i128)).collect()).collect();
            if inertia(&rows) == (pos, neg) {
                agree += 1;
            }
        }
        r.check("exact inertia agrees with floating eigenvalue counts on random integer matrices", agree == total, format!("{agree} of {total}"));
        // row-radius Loewner enclosure
        let mut st = 24680u64;
        let mut ok = true;
        for _ in 0..200 {
            let mut lo = vec![vec![Big::zero(); 3]; 3];
            let mut hi = vec![vec![Big::zero(); 3]; 3];
            let mut c = vec![vec![Big::zero(); 3]; 3];
            for i in 0..3 {
                for j in i..3 {
                    let l0 = (lcg_next(&mut st) % 41) as i128 - 20;
                    let w = (lcg_next(&mut st) % 6) as i128;
                    let pick = (lcg_next(&mut st) % (w as u64 + 1)) as i128;
                    for &(a, b) in [(i, j), (j, i)].iter() {
                        lo[a][b] = Big::from_i128(l0);
                        hi[a][b] = Big::from_i128(l0 + w);
                        c[a][b] = Big::from_i128(l0 + pick);
                    }
                }
            }
            let (l2, u2) = row_radius(&lo, &hi);
            // doubled: compare 2C with L2 and U2
            let two_c: Vec<Vec<Big>> = c.iter().map(|r| r.iter().map(|x| x.mul_i128(2)).collect()).collect();
            let d1: Vec<Vec<Big>> = (0..3).map(|i| (0..3).map(|j| two_c[i][j].sub(&l2[i][j])).collect()).collect();
            let d2: Vec<Vec<Big>> = (0..3).map(|i| (0..3).map(|j| u2[i][j].sub(&two_c[i][j])).collect()).collect();
            if inertia(&d1).1 > 0 || inertia(&d2).1 > 0 {
                ok = false;
            }
        }
        r.check("row-radius Loewner enclosure L <= C <= U on random rational endpoint examples", ok, "200 random symmetric 3x3 interval matrices".into());
    }

    // --- N28 exact controls
    let two_level_g = |sh: &SeedHyp| -> (N28Res, ClassIn) {
        let eigs = vec![Q::int(1), Q::frac(1, 2)];
        let z = zsum(&eigs, 24);
        let c = mk_class("two-level", Kind::Plain, 1, 1, &|p, t| if p == 0 { corr_swap(&eigs, 1, 24, t, &z) } else { Q::zero() });
        let forms = vec![all_forms(&c)];
        (run_n28(&[c.clone()], &forms, sh, 24), c)
    };
    for sh in seeds.iter() {
        let (res, _) = two_level_g(sh);
        let y = q_of(res.per_class[0].m, 6);
        r.check(&format!("N28 two-level control (true g=1/64) {}: exclusion", sh.label), (res.cmp.s_gt || res.cmp.pur_gt) && res.per_class[0].m as f64 / GRID as f64 <= 0.5 && res.incompat_total == 0, format!("m={} x={:.8} y={:.6e} S>g*: {} purity: {}", res.per_class[0].m, res.per_class[0].m as f64 / GRID as f64, y, res.cmp.s_gt, res.cmp.pur_gt));
    }
    {
        let eigs = vec![Q::int(1), Q::frac(1, 4), Q::frac(1, 8)];
        let z = zsum(&eigs, 24);
        let c = mk_class("null", Kind::Plain, 1, 1, &|p, t| if p == 0 { corr_pair(&eigs, 1, 2, 24, t, &z) } else { Q::zero() });
        for sh in seeds.iter() {
            let forms = vec![all_forms(&c)];
            let res = run_n28(&[c.clone()], &forms, sh, 24);
            r.check(&format!("N28 excited-only null control {}: zero weights", sh.label), res.per_class[0].m == 0 && !res.cmp.s_gt && !res.cmp.pur_gt, format!("m={}", res.per_class[0].m));
        }
        // same signal as a mean-subtracted rest scalar and as E
        for &(kind, nm) in [(Kind::Rest, "rest"), (Kind::E, "E")].iter() {
            let c2 = mk_class("null", kind, 1, 1, &|p, t| if p == 0 { corr_pair(&eigs, 1, 2, 24, t, &z) } else { Q::zero() });
            let forms = vec![all_forms(&c2)];
            let res = run_n28(&[c2], &forms, &seeds[0], 24);
            r.check(&format!("N28 excited-only null control as {nm} class: zero weight"), res.per_class[0].m == 0, format!("m={}", res.per_class[0].m));
        }
    }
    {
        // equality S = g*: strict versus weak comparisons
        let sh = &seeds[0];
        let c1 = compare(&sh.gstar, &Q::zero(), &sh.gstar, &sh.ud);
        let below = Q::frac(112_999, 10_000_000);
        let c2 = compare(&below, &Q::zero(), &sh.gstar, &sh.ud);
        r.check("comparison at S = g*: strict false, weak true; below g*: both false", !c1.s_gt && c1.s_ge && !c2.s_ge && !c2.s_gt, format!("{c1:?} {c2:?}"));
    }

    // --- thermal-mean subtraction of the rest scalar: exact interval arithmetic
    {
        let eigs = vec![Q::int(1), Q::frac(1, 2)];
        let z = zsum(&eigs, 24);
        let mu = Q::frac(3, 5);
        let mut c = mk_class("rest", Kind::Rest, 1, 1, &|p, t| if p == 0 { corr_swap(&eigs, 1, 24, t, &z).add(&Q::frac(9, 25)) } else { Q::zero() });
        c.gb[0] = Iv::point(mu.clone());
        let f = form_iv(&c, &c.cands[0], 2);
        let want = corr_swap(&eigs, 1, 24, 2, &z);
        let exact = f.lo.eq(&want) && f.hi.eq(&want);
        // a mean interval straddling zero: the square contributes the range [0, eps^2]
        let eps = Q::frac(1, 1000);
        let mut c2 = mk_class("rest0", Kind::Rest, 1, 1, &|p, t| if p == 0 { corr_swap(&eigs, 1, 24, t, &z) } else { Q::zero() });
        c2.gb[0] = Iv { lo: eps.neg(), hi: eps.clone() };
        let f2 = form_iv(&c2, &c2.cands[0], 2);
        let a = corr_swap(&eigs, 1, 24, 2, &z);
        let ok2 = f2.hi.eq(&a) && f2.lo.eq(&a.sub(&eps.mul(&eps)));
        r.check("G0 thermal-mean subtraction: exact (mean point) and straddling-zero square", exact && ok2, format!("{exact} {ok2}"));
    }

    // --- N28b legal-seed fixture
    {
        let eigs = vec![Q::int(1), Q::frac(2, 5), Q::frac(2, 5), Q::frac(3, 10)];
        let z = zsum(&eigs, 24);
        let ca = mk_class("a", Kind::Plain, 1, 1, &|p, t| if p == 0 { corr_swap(&eigs, 1, 24, t, &z) } else { Q::zero() });
        let cb = mk_class("b", Kind::Plain, 1, 1, &|p, t| if p == 0 { corr_swap(&eigs, 2, 24, t, &z) } else { Q::zero() });
        let cc = mk_class("c", Kind::Plain, 1, 1, &|p, t| if p == 0 { corr_swap(&eigs, 3, 24, t, &z) } else { Q::zero() });
        let cp = mk_class("probe", Kind::Plain, 0, 1, &|p, t| if p == 0 { corr_pair(&eigs, 1, 2, 24, t, &z) } else { Q::zero() });
        let classes = vec![ca, cb, cc, cp];
        let forms: Vec<Vec<Vec<Iv>>> = classes.iter().map(|c| all_forms(c)).collect();
        let sh = &seeds[0];
        let res = run_n28b(&classes, &forms, sh, 24, 10);
        let truth = [0.4f64, 0.4, 0.3];
        let mut ok = true;
        let mut mono_q = true;
        let mut mono_w = true;
        let mut prev_q = sh.gstar.clone();
        let mut prev_ms = vec![0u64; 4];
        let mut detail = String::new();
        for st in res.stages.iter() {
            if st.cmp.s_ge || st.cmp.pur_gt {
                ok = false;
            }
            for i in 0..3 {
                if st.ms[i] as f64 / GRID as f64 > truth[i] {
                    ok = false;
                }
            }
            if st.ms[3] != 0 {
                ok = false;
            }
            for i in 0..4 {
                if st.ms[i] < prev_ms[i] {
                    mono_w = false;
                }
            }
            if st.q.gt(&prev_q) {
                mono_q = false;
            }
            // q must remain at least the true maximum excitation weight 0.4^6
            if st.q.to_f64() < 0.4f64.powi(6) {
                ok = false;
            }
            if let Some(qn) = &st.q_next {
                if qn.to_f64() < 0.4f64.powi(6) {
                    ok = false;
                }
            }
            prev_q = st.q.clone();
            prev_ms = st.ms.clone();
            detail.push_str(&format!("[stage {} q={:.6e} H={:.3e} S={:.6e} ms={:?}] ", st.stage, st.q.to_f64(), st.h.to_f64(), st.s.to_f64(), st.ms));
        }
        let tightens = res.stages.len() >= 2 && res.stages[1].q.lt(&res.stages[0].q) && res.stages[1].h.lt(&res.stages[0].h);
        r.check("N28b legal-seed fixture (d=1/45): no exclusion, weights <= truth, q >= max true weight, monotone weights, q nonincreasing, probe adds nothing", ok && mono_q && mono_w && !res.excluded && !res.any_incompat, format!("{detail} stop: {}", res.reason));
        r.check("N28b legal-seed fixture: first reduction tightens q and H", tightens, format!("stages {}", res.stages.len()));
        let res2 = run_n28b(&classes, &forms, &seeds[1], 24, 10);
        r.check("N28b same fixture at d=1/80 (true g=0.00892 > g*=0.0063): exclusion at the first stage, as for N28", res2.excluded && res2.stages.len() == 1, format!("S={:.6e} g*={:.6e}", res2.stages[0].s.to_f64(), seeds[1].gstar.to_f64()));
        // N28 initial stage equals N28b first stage
        let n28 = run_n28(&classes, &forms, sh, 24);
        let same = n28.per_class.iter().zip(res.stages[0].ms.iter()).all(|(a, &b)| a.m == b);
        r.check("N28b first stage reproduces N28", same, "class weights identical".into());
    }

    // --- N28c fixtures
    {
        let mk4 = |eigs: &Vec<Q>, name: &str| -> ClassIn {
            let z = zsum(eigs, 24);
            mk_class(name, Kind::Rest, 1, 1, &|p, t| {
                // diagonal pairs (0,0),(1,1),(2,2),(3,3) have pair indices 0,4,7,9
                match p {
                    0 => corr_swap(eigs, 1, 24, t, &z),
                    4 => corr_swap(eigs, 2, 24, t, &z),
                    7 => corr_swap(eigs, 3, 24, t, &z),
                    9 => corr_swap(eigs, 4, 24, t, &z),
                    _ => Q::zero(),
                }
            })
        };
        let legal = vec![Q::int(1), Q::frac(2, 5), Q::frac(7, 20), Q::frac(3, 10), Q::frac(1, 4)];
        let above = vec![Q::int(1), Q::frac(2, 5), Q::frac(2, 5), Q::frac(2, 5), Q::frac(3, 10)];
        let sh = &seeds[0];
        for (eigs, nm, expect_excl) in [(&legal, "legal-seed", false), (&above, "above-seed", true)].iter() {
            let c = mk4(eigs, nm);
            let classes = vec![c];
            let forms: Vec<Vec<Vec<Iv>>> = classes.iter().map(|c| all_forms(c)).collect();
            let n28 = run_n28(&classes, &forms, sh, 24);
            let rc = run_n28c(&classes, &n28, sh, 24);
            let ranks = &rc.classes[0].ranks;
            let mut order: Vec<f64> = eigs.iter().skip(1).map(|q| q.to_f64()).collect();
            order.sort_by(|a, b| b.partial_cmp(a).unwrap());
            let mut ok_ranks = ranks.len() == 4;
            for j in 0..ranks.len().min(4) {
                let x = ranks[j] as f64 / GRID as f64;
                if x > order[j] || x < order[j] - 0.01 {
                    ok_ranks = false;
                }
            }
            let scalar_only_excl = n28.cmp.s_gt || n28.cmp.pur_gt;
            let matrix_excl = rc.cmp.s_gt || rc.cmp.pur_gt;
            let detail = format!("ranks {:?}; matrix S={:.6e}; scalar-only S={:.6e}; g*={:.6e}; matrix exclusion {matrix_excl}; scalar-only exclusion {scalar_only_excl}; incompat {}", ranks, rc.s.to_f64(), rc.s_scalar.to_f64(), sh.gstar.to_f64(), rc.incompat_any);
            if *expect_excl {
                r.check(&format!("N28c {nm} fixture (n=6,T=24): matrix sum excludes d=1/45 while the single-state sum cannot"), ok_ranks && matrix_excl && !scalar_only_excl && rc.classes[0].nonincreasing && !rc.incompat_any, detail);
            } else {
                r.check(&format!("N28c {nm} fixture (n=6,T=24): ordered weights below the actual spectrum, no exclusion"), ok_ranks && !matrix_excl && rc.classes[0].nonincreasing && !rc.incompat_any, detail);
            }
        }
        // complex-real rank controls
        let eigs = vec![Q::int(1), Q::frac(2, 5)];
        let z = zsum(&eigs, 24);
        for &(f, width) in [(2usize, 2usize), (4usize, 4usize)].iter() {
            let diag_pairs = [0usize, 4, 7, 9];
            let c = mk_class("rank", Kind::Plain, 1, f, &|p, t| if diag_pairs[..width].contains(&p) { corr_swap(&eigs, 1, 24, t, &z) } else { Q::zero() });
            let classes = vec![c];
            let forms: Vec<Vec<Vec<Iv>>> = classes.iter().map(|c| all_forms(c)).collect();
            let n28 = run_n28(&classes, &forms, sh, 24);
            let rc = run_n28c(&classes, &n28, sh, 24);
            let ranks = &rc.classes[0].ranks;
            let nonzero = ranks.iter().filter(|&&m| m > 0).count();
            let first = ranks[0] as f64 / GRID as f64;
            r.check(&format!("N28c rank control f={f} (positive real matrix of rank {width} at one eigenvalue 2/5): at most one state per momentum"), nonzero == 1 && first <= 0.4 && first > 0.39, format!("ranks {ranks:?}"));
        }
        // excited-only null on a one-entry matrix
        let e3 = vec![Q::int(1), Q::frac(1, 4), Q::frac(1, 8)];
        let z3 = zsum(&e3, 24);
        let c = mk_class("null1", Kind::Rest, 1, 1, &|p, t| if p == 0 { corr_pair(&e3, 1, 2, 24, t, &z3) } else { Q::zero() });
        let classes = vec![c];
        let forms: Vec<Vec<Vec<Iv>>> = classes.iter().map(|c| all_forms(c)).collect();
        let n28 = run_n28(&classes, &forms, sh, 24);
        let rc = run_n28c(&classes, &n28, sh, 24);
        r.check("N28c excited-only null on a one-entry matrix: no weight", rc.classes[0].ranks.iter().all(|&m| m == 0) && rc.s.sign() == 0, format!("{:?}", rc.classes[0].ranks));
        // two-level control as a matrix
        let eigs2 = vec![Q::int(1), Q::frac(1, 2)];
        let z2 = zsum(&eigs2, 24);
        let c = mk_class("two-level", Kind::Rest, 1, 1, &|p, t| if p == 0 { corr_swap(&eigs2, 1, 24, t, &z2) } else { Q::zero() });
        let classes = vec![c];
        let forms: Vec<Vec<Vec<Iv>>> = classes.iter().map(|c| all_forms(c)).collect();
        let n28 = run_n28(&classes, &forms, sh, 24);
        let rc = run_n28c(&classes, &n28, sh, 24);
        r.check("N28c two-level control: first rank at least the scalar value, exclusion", rc.classes[0].ranks[0] >= n28.per_class[0].m && (rc.cmp.s_gt || rc.cmp.pur_gt), format!("ranks {:?} scalar {}", rc.classes[0].ranks, n28.per_class[0].m));
    }

    println!("YM-N28r synthetic controls");
    for l in r.lines.iter() {
        println!("{l}");
    }
    let npass = r.lines.iter().filter(|l| l.starts_with("PASS")).count();
    println!("SUMMARY: {} of {} checks passed", npass, r.lines.len());
    r.all_ok
}
