//! YM-N22c producer reduction (G8 cell), from the YM-N22 G6 reducer with only the
//! side (n = 8), the coupling (β = 2.4108) and the seed band (6250…) changed.
//! Original header: adapted from YM-N20 `reduce.rs` for
//! (n,β)=(6,2.3235), seed band 6240…, stage-1 interacting draws 512, held-out
//! 384 chains, and pilot B≤64 as in N20b. Haar/interacting marginals and scores
//! are fitted on this packet's streams before production; they are not N20's
//! β=2.3898 constants. One aligned draw from each of at most four independent
//! compressed chains is resident at a time; later statistics retain scalar series.
use std::io::{BufRead, BufReader, Read};
use std::path::Path;
use std::process::{Child, ChildStdout, Command, Stdio};

#[derive(Clone, Copy)]
struct Spec {
    n: usize,
    c: usize,
    s: usize,
    j: usize,
    warm: usize,
    draws: usize,
    stride: usize,
}
impl Spec {
    fn new(n: usize, c: usize, s: usize, j: usize, b: usize) -> Self {
        assert_eq!(n, 8, "N22c G8 only");
        let (num, warm, draws, stride) = match (s, c) {
            // Optional Haar remeasurement (same measure as N20); primary stage-1 is interacting.
            (1, 0) => (8, 2, 256, 1),
            (1, 1) => (8, 4096, 512, 8),
            (2, 1) => (8, 4096, 512, 8),
            (3, 1) => (8, 4096, 1024, 8),
            (4, 0) => (16, 2, 256, 1),
            // N20b rule: B≤64 keeps N20 chain lengths; P=192 ⇒ 384 chains.
            (5, 1) if [4, 8, 16, 32, 64].contains(&b) => {
                (384, 4096.max(32 * b), 1024.max(16 * b), 8)
            }
            _ => panic!("unregistered stage"),
        };
        assert!(j < num);
        Self {
            n,
            c,
            s,
            j,
            warm,
            draws,
            stride,
        }
    }
    fn header(self) -> String {
        let beta = if self.c == 0 { "0" } else { "2.4108" };
        let start = if self.j / 2 % 2 == 0 { "hot" } else { "cold" };
        let seed = 6_250_000_000u64 + 100_000 * self.c as u64 + 1_000 * self.s as u64 + self.j as u64;
        format!(
            "N20v1 n={} beta={beta} seed={seed} start={start} warm={} draws={} stride={}\n",
            self.n, self.warm, self.draws, self.stride
        )
    }
}
struct Reader {
    file: Child,
    stream: BufReader<ChildStdout>,
    spec: Spec,
    index: usize,
    raw: Vec<u8>,
}
struct Slice {
    sum: [f64; 3],
    v: Vec<f32>,
}
struct Draw {
    s: [Slice; 2],
    diag: [f64; 3],
}
impl Reader {
    fn open(raw: &Path, spec: Spec) -> Self {
        let path = raw.join(format!(
            "s{}-n{}-c{}-j{:03}.zst",
            spec.s, spec.n, spec.c, spec.j
        ));
        let mut file = Command::new("zstd")
            .args(["-qdc", "--"])
            .arg(path)
            .stdout(Stdio::piped())
            .spawn()
            .expect("zstd");
        let mut stream = BufReader::new(file.stdout.take().unwrap());
        let mut line = String::new();
        stream.read_line(&mut line).unwrap();
        assert_eq!(line, spec.header());
        Self {
            file,
            stream,
            spec,
            index: 0,
            raw: vec![0; 76 + 8 * spec.n.pow(3)],
        }
    }
    fn next(&mut self) -> Draw {
        assert!(self.index < self.spec.draws);
        self.stream.read_exact(&mut self.raw).unwrap();
        let row = &self.raw;
        self.index += 1;
        assert_eq!(
            u32::from_le_bytes(row[..4].try_into().unwrap()) as usize,
            self.spec.warm + self.spec.stride * self.index
        );
        let f64_at = |off: usize| f64::from_le_bytes(row[off..off + 8].try_into().unwrap());
        let diag: [f64; 3] = std::array::from_fn(|i| f64_at(4 + 8 * i));
        let volume = self.spec.n.pow(3);
        let line_bound = (2 * self.spec.n).pow(2) as f64 + 1e-6;
        assert!(
            diag.iter().all(|v| v.is_finite())
                && (0.0..=1.000001).contains(&diag[0])
                && diag[1].abs() <= 1.000001
                && (0.0..=line_bound).contains(&diag[2])
        );
        let s = std::array::from_fn(|t| {
            let off = 28 + t * (24 + 4 * volume);
            let sum: [f64; 3] = std::array::from_fn(|i| f64_at(off + 8 * i));
            assert!(sum.iter().all(|x| x.is_finite() && x.abs() <= line_bound));
            let v: Vec<_> = row[off + 24..off + 24 + 4 * volume]
                .chunks_exact(4)
                .map(|x| f32::from_le_bytes(x.try_into().unwrap()))
                .collect();
            assert!(v.iter().all(|x| x.is_finite() && x.abs() <= 1.000001));
            Slice { sum, v }
        });
        let mean_v = s
            .iter()
            .flat_map(|x| x.v.iter().map(|v| *v as f64))
            .sum::<f64>()
            / (2 * volume) as f64;
        let mean_w = s.iter().flat_map(|x| x.sum).map(f64::abs).sum::<f64>() / 6.;
        assert!((mean_v - diag[1]).abs() < 1e-7 && (mean_w - diag[2]).abs() < 1e-9);
        Draw { s, diag }
    }
    fn end(mut self) {
        assert_eq!(self.index, self.spec.draws);
        let mut tail = [0; 1];
        assert_eq!(self.stream.read(&mut tail).unwrap(), 0);
        assert!(self.file.wait().unwrap().success());
    }
}
fn walk<const N: usize>(
    raw: &Path,
    n: usize,
    c: usize,
    stage: usize,
    first: usize,
    b: usize,
    mut visit: impl FnMut(&[Draw; N]),
) {
    let mut readers: [Reader; N] =
        std::array::from_fn(|j| Reader::open(raw, Spec::new(n, c, stage, first + j, b)));
    for _ in 0..readers[0].spec.draws {
        visit(&std::array::from_fn(|j| readers[j].next()));
    }
    for r in readers {
        r.end();
    }
}
fn mean(x: &[f64]) -> f64 {
    assert!(!x.is_empty());
    x.iter().sum::<f64>() / x.len() as f64
}
fn median(v: &mut [f64]) -> f64 {
    assert!(!v.is_empty());
    v.sort_unstable_by(f64::total_cmp);
    (v[v.len() / 2] + v[(v.len() - 1) / 2]) * 0.5
}
fn cov(x: &Slice, y: &Slice, m: f64) -> f64 {
    assert_eq!(x.v.len(), y.v.len());
    x.v.iter()
        .zip(&y.v)
        .map(|(a, b)| (*a as f64 - m) * (*b as f64 - m))
        .sum::<f64>()
        / x.v.len() as f64
}
#[derive(Clone, Copy)]
struct Marg {
    m: f64,
    u: f64,
    vs: f64,
}
fn center(raw: &Path, n: usize, c: usize) -> Marg {
    let (mut total, mut count, mut winding) = (0.0, 0usize, Vec::new());
    for j in 0..4 {
        walk::<1>(raw, n, c, 1, j, 0, |[x]| {
            for side in &x.s {
                for a in &side.v {
                    total += *a as f64;
                    count += 1;
                }
                winding.extend(side.sum.map(f64::abs));
            }
        });
    }
    let m = total / count as f64;
    let vs = median(&mut winding);
    assert!(vs > 0.);
    let mut cross = Vec::new();
    for j in [4, 6] {
        walk::<2>(raw, n, c, 1, j, 0, |[x, y]| {
            cross.push(cov(&x.s[0], &y.s[1], m));
            cross.push(cov(&y.s[0], &x.s[1], m));
        });
    }
    Marg {
        m,
        u: median(&mut cross),
        vs,
    }
}
fn load_marg(path: &Path, n: usize, c: usize) -> Marg {
    let t = std::fs::read_to_string(path).unwrap();
    let rows: Vec<_> = t.lines().collect();
    assert_eq!(rows.len(), 4);
    assert_eq!(rows[0], format!("N22 marginal n={n} c={c}"));
    let val = |i: usize, k: &str| -> f64 { rows[i].strip_prefix(k).unwrap().parse().unwrap() };
    let result = Marg {
        m: val(1, "m "),
        u: val(2, "u "),
        vs: val(3, "vs "),
    };
    assert!(result.m.is_finite() && result.u.is_finite() && result.vs > 0.);
    result
}
#[derive(Clone, Copy, Debug)]
struct Fit {
    form: usize,
    a: f64,
    b: f64,
}
impl Fit {
    fn trivial(self) -> bool {
        self.a == 0. && self.b == 0.
    }
    fn eval(self, x: &Contrast) -> (f64, f64) {
        let d = self.a * x.z[self.form] + self.b * x.h;
        ((-d).exp(), d.sinh())
    }
}
const AV: [f64; 8] = [0., 0.25, 0.5, 0.75, 1., 1.5, 2., 3.];
const BV: [f64; 6] = [0., 0.125, 0.25, 0.5, 0.75, 1.];
fn grid() -> Vec<Fit> {
    let mut all = Vec::new();
    for form in 0..2 {
        for a in AV {
            for b in BV {
                all.push(Fit { form, a, b });
            }
        }
    }
    all
}
fn z(s: &Slice, form: usize, vs: f64) -> [f64; 3] {
    s.sum.map(|v| {
        if form == 0 {
            if v == 0. {
                0.
            } else {
                v.signum()
            }
        } else {
            (v / vs).clamp(-2., 2.) / 2.
        }
    })
}
struct Contrast {
    z: [f64; 2],
    h: f64,
    cross: f64,
}
fn contrast(x: &Slice, y: &Slice, v: &Slice, w: &Slice, m: Marg) -> Contrast {
    let z = std::array::from_fn(|form| {
        let [a, b, c, d] = [x, y, v, w].map(|s| z(s, form, m.vs));
        (0..3).map(|i| (a[i] - c[i]) * (b[i] - d[i])).sum::<f64>() / 6.
    });
    let event = |a, b| if cov(a, b, m.m) > m.u { 1. } else { 0. };
    let cross = (event(x, w) + event(v, y)) / 2.;
    Contrast {
        z,
        h: (event(x, y) + event(v, w)) / 2. - cross,
        cross,
    }
}
fn fit(raw: &Path, n: usize, m: Marg) {
    let options = grid();
    let mut sums = vec![0.; options.len()];
    let mut count = 0;
    for j in (0..8).step_by(2) {
        walk::<2>(raw, n, 1, 2, j, 0, |[one, two]| {
            let x = contrast(&one.s[0], &one.s[1], &two.s[0], &two.s[1], m);
            for (s, f) in sums.iter_mut().zip(&options) {
                *s += f.eval(&x).0;
            }
            count += 1;
        });
    }
    for s in &mut sums {
        *s /= count as f64;
    }
    let pick = |winding: bool| {
        let keep = |f: &&Fit| !winding || f.b == 0.;
        let best = options
            .iter()
            .zip(&sums)
            .filter(|(f, _)| keep(f))
            .map(|(_, x)| *x)
            .fold(f64::INFINITY, f64::min);
        let (f, w) = options
            .iter()
            .zip(&sums)
            .find(|(f, w)| keep(f) && **w <= best + 1e-12)
            .unwrap();
        (*f, *w)
    };
    let (joint, jw) = pick(false);
    let (wind, ww) = pick(true);
    assert!(jw <= ww + 1.0001e-12);
    println!("N22 fit n={n}");
    for (name, f, w) in [("joint", joint, jw), ("winding", wind, ww)] {
        println!("{name} {} {} {} {:.17e}", f.form, f.a, f.b, w);
    }
}
fn load_fit(path: &Path, n: usize) -> [Fit; 2] {
    let t = std::fs::read_to_string(path).unwrap();
    let mut l = t.lines();
    assert_eq!(l.next().unwrap(), format!("N22 fit n={n}"));
    ["joint", "winding"].map(|name| {
        let v: Vec<_> = l.next().unwrap().split_whitespace().collect();
        assert_eq!(v[0], name);
        let f = Fit {
            form: v[1].parse().unwrap(),
            a: v[2].parse().unwrap(),
            b: v[3].parse().unwrap(),
        };
        assert!(
            f.form < 2 && AV.contains(&f.a) && BV.contains(&f.b) && (name == "joint" || f.b == 0.)
        );
        f
    })
}

struct Tau {
    value: f64,
    lag: usize,
    constant: bool,
    capped: bool,
}
fn tau(x: &[f64]) -> Tau {
    if x.iter().all(|&y| y == x[0]) {
        return Tau {
            value: 0.5,
            lag: 0,
            constant: true,
            capped: false,
        };
    }
    let mid = mean(x);
    let r: Vec<_> = x.iter().map(|v| v - mid).collect();
    let v = r.iter().map(|a| a * a).sum::<f64>();
    assert!(v > 0.);
    let gamma = |k: usize| {
        r[k..]
            .iter()
            .zip(&r[..r.len() - k])
            .map(|(a, b)| a * b)
            .sum::<f64>()
            / v
    };
    let mut value = 0.5;
    for k in (1..128).step_by(2) {
        let sum = gamma(k) + gamma(k + 1);
        if sum <= 0. {
            return Tau {
                value,
                lag: k + 1,
                constant: false,
                // N20b registration rule 3: a first nonpositive Gamma at lags (127,128) closes the series.
                capped: false,
            };
        }
        value += sum;
    }
    Tau {
        value,
        lag: 128,
        constant: false,
        capped: true,
    }
}
fn pilot(raw: &Path, n: usize, m: Marg, f: [Fit; 2]) {
    let (mut max_tau, mut capped, mut variable) = (0.5f64, false, false);
    for j in (0..8).step_by(2) {
        let mut series: [Vec<f64>; 8] = std::array::from_fn(|_| Vec::new());
        walk::<2>(raw, n, 1, 3, j, 0, |[x, y]| {
            let z = contrast(&x.s[0], &x.s[1], &y.s[0], &y.s[1], m);
            series[0].push(f[0].eval(&z).0);
            series[1].push(f[1].eval(&z).0);
            for i in 0..3 {
                series[2 + i].push(x.diag[i]);
                series[5 + i].push(y.diag[i]);
            }
        });
        for (k, v) in series.iter().enumerate() {
            let a = tau(v);
            max_tau = max_tau.max(a.value);
            capped |= a.capped;
            variable |= k == 0 && !a.constant;
            println!(
                "PILOT pair={} series={} tau={:.10} lag={} constant={} capped={}",
                j / 2,
                [
                    "joint",
                    "winding",
                    "time-A",
                    "block-A",
                    "spatial-A",
                    "time-B",
                    "block-B",
                    "spatial-B"
                ][k],
                a.value,
                a.lag,
                a.constant,
                a.capped
            );
        }
    }
    let b = ((8. * max_tau).ceil() as usize).max(4).next_power_of_two();
    if f[0].trivial() {
        println!("TRIVIAL primary");
    } else if variable && !capped && b <= 64 {
        println!(
            "WARM {} DRAWS {} STRIDE 8",
            4096.max(32 * b),
            1024.max(16 * b)
        );
        println!("ELIGIBLE block={b}");
    } else {
        println!("HOLD block={b} variable={variable} capped={capped}");
    }
}

const JOINT: usize = 0;
const ODD_J: usize = 1;
const WIND: usize = 2;
const ODD_W: usize = 3;
const DIFFERENCE: usize = 4;
const CROSS: usize = 5;
const TEMP: usize = 6;
const BLOCK: usize = 7;
const SPATIAL: usize = 8;
struct Series {
    v: [Vec<f64>; 9],
}
impl Series {
    fn new() -> Self {
        Self {
            v: std::array::from_fn(|_| Vec::new()),
        }
    }
    fn add(&mut self, x: &Draw, y: &Draw, z: &Draw, w: &Draw, m: Marg, f: [Fit; 2]) {
        let d = contrast(&x.s[0], &y.s[1], &z.s[0], &w.s[1], m);
        let (j, sj) = f[0].eval(&d);
        let (k, sk) = f[1].eval(&d);
        let vals = [
            j,
            sj,
            k,
            sk,
            j - k,
            d.cross,
            (x.diag[0] + z.diag[0]) / 2.,
            (x.diag[1] + z.diag[1]) / 2.,
            (x.diag[2] + z.diag[2]) / (2. * m.vs),
        ];
        for (series, y) in self.v.iter_mut().zip(vals) {
            series.push(y);
        }
    }
}
fn se(x: &[f64]) -> f64 {
    let m = mean(x);
    assert!(x.len() >= 2);
    (x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (x.len() * (x.len() - 1)) as f64).sqrt()
}
struct Summary {
    value: f64,
    errs: [f64; 3],
}
impl Summary {
    fn se(&self) -> f64 {
        self.errs.iter().copied().fold(0., f64::max)
    }
    fn interval(&self) -> (f64, f64) {
        (self.value - 3.8 * self.se(), self.value + 3.8 * self.se())
    }
}
fn summary(data: &[&Series], index: usize, b: usize) -> Summary {
    let pair: Vec<_> = data.iter().map(|s| mean(&s.v[index])).collect();
    let err = |size| {
        let mut pooled = Vec::new();
        for d in data {
            assert_eq!(d.v[index].len() % size, 0);
            pooled.extend(d.v[index].chunks_exact(size).map(mean));
        }
        se(&pooled)
    };
    Summary {
        value: mean(&pair),
        errs: [se(&pair), err(b), err(2 * b)],
    }
}
fn show(name: &str, data: &[&Series], key: usize, b: usize) -> Summary {
    let s = summary(data, key, b);
    let (lo, hi) = s.interval();
    println!("{name} mean={:.12} se={:.12} pair={:.12} batch={:.12} double={:.12} low={lo:.12} high={hi:.12}",s.value,s.se(),s.errs[0],s.errs[1],s.errs[2]);
    s
}
fn null_gate(name: &str, data: &[&Series], b: usize, f: [Fit; 2]) -> bool {
    let mut ok = true;
    for ((tag, w, s), fit) in [("joint", JOINT, ODD_J), ("winding", WIND, ODD_W)]
        .into_iter()
        .zip(f)
    {
        if fit.trivial() {
            println!("{name} {tag} exact trivial");
            continue;
        }
        let weight = show(&format!("{name} {tag} W"), data, w, b);
        let odd = show(&format!("{name} {tag} S"), data, s, b);
        let pass = odd.value.abs() <= (3.8 * odd.se()).max(0.008) && weight.interval().1 >= 1.;
        println!("{name} {tag} pass={pass}");
        ok &= pass;
    }
    let cross = summary(data, CROSS, b).value;
    let valid = (0.30..=0.70).contains(&cross);
    println!("{name} mismatch_prevalence={cross:.12} pass={valid}");
    ok && valid
}
fn starts(name: &str, data: &[&Series], idx: usize, b: usize, floor: f64) -> bool {
    let a: Vec<_> = data.iter().copied().step_by(2).collect();
    let c: Vec<_> = data.iter().copied().skip(1).step_by(2).collect();
    let hot = summary(&a, idx, b);
    let cold = summary(&c, idx, b);
    let dif = (hot.value - cold.value).abs();
    // N20b registration rule 7: plain pair-level standard errors of the hot and cold groups.
    let limit = (3.8 * hot.errs[0].hypot(cold.errs[0])).max(floor);
    let pass = dif <= limit;
    println!(
        "START {name} hot={:.12} cold={:.12} diff={dif:.12} limit={limit:.12} pass={pass}",
        hot.value, cold.value
    );
    pass
}
fn report(raw: &Path, n: usize, c: usize, b: usize, m: Marg, f: [Fit; 2], haar: bool) {
    let (stage, chains) = if c == 0 {
        assert_eq!(b, 8);
        (4, 16)
    } else {
        (5, 384)
    };
    let mut real = Vec::new();
    let mut permuted = Vec::new();
    for j in (0..chains).step_by(4) {
        let (mut ab, mut cd, mut swap) = (Series::new(), Series::new(), Series::new());
        walk::<4>(raw, n, c, stage, j, b, |[a, b, c, d]| {
            ab.add(a, a, b, b, m, f);
            cd.add(c, c, d, d, m, f);
            swap.add(a, b, c, d, m, f);
        });
        real.extend([ab, cd]);
        permuted.push(swap);
    }
    let main: Vec<_> = real.iter().collect();
    let product: Vec<_> = permuted.iter().collect();
    println!(
        "N22 {} n={n} pairs={} draws={} block={b}",
        if c == 0 { "Haar" } else { "held-out" },
        main.len(),
        main[0].v[0].len()
    );
    if c == 0 {
        let pass = null_gate("HAAR", &main, b, f);
        println!("HAAR {}", if pass { "PASS" } else { "FAIL" });
        return;
    }
    let joint = show("JOINT", &main, JOINT, b);
    show("WINDING", &main, WIND, b);
    show("PAIRED DIFFERENCE", &main, DIFFERENCE, b);
    let mut ok = haar;
    ok &= null_gate("PRODUCT", &product, b, f);
    for (key, name, floor) in [
        (JOINT, "joint", 0.008),
        (WIND, "winding", 0.008),
        (BLOCK, "block", 0.002),
        (TEMP, "abs-temp", 0.015),
        (SPATIAL, "abs-space-over-vs", 0.05),
    ] {
        if (key == JOINT && f[0].trivial()) || (key == WIND && f[1].trivial()) {
            continue;
        }
        ok &= starts(name, &main, key, b, floor);
    }
    let precision = joint.se() > 0. && 3.8 * joint.se() <= 0.006;
    ok &= precision;
    println!("GATES haar={haar} precision={precision} all={ok}");
    let (lo, hi) = joint.interval();
    for denom in [45., 80.] {
        let line = (-1.0f64 / denom).exp();
        let call = if f[0].trivial() {
            "TRIVIAL"
        } else if !ok {
            "INCONCLUSIVE_GATES"
        } else if hi < line {
            "EXCLUDES"
        } else if lo > line {
            "WITNESS_ABOVE"
        } else {
            "INCONCLUSIVE_INTERVAL"
        };
        println!(
            "{} 1/{denom} line={line:.12} {call}",
            if denom == 45. {
                "PRIMARY"
            } else {
                "DESCRIPTIVE"
            }
        );
    }
}
fn checks() {
    assert_eq!(median(&mut [4., 1., 3., 2.]), 2.5);
    let s = |v| Slice {
        sum: [v, v, v],
        v: vec![v as f32; 2],
    };
    let a = s(1.);
    let b = s(-1.);
    let m = Marg {
        m: 0.,
        u: 0.,
        vs: 1.,
    };
    let straight = contrast(&a, &a, &b, &b, m);
    let crossed = contrast(&a, &b, &b, &a, m);
    assert_eq!(straight.z, [2., 0.5]);
    assert_eq!(straight.h, 1.);
    assert_eq!(straight.cross, 0.);
    let f = Fit {
        form: 1,
        a: 0.5,
        b: 0.25,
    };
    let (w, odd) = f.eval(&straight);
    let (v, neg) = f.eval(&crossed);
    assert!((w * v - 1.).abs() < 1e-14 && odd == -neg && (w - (-0.5f64).exp()).abs() < 1e-15);
    assert_eq!(z(&s(0.), 0, 1.), [0.; 3]);
    assert_eq!(z(&s(7.), 1, 1.), [1.; 3]);
    assert!(tau(&vec![0.1; 1024]).constant);
    println!("median, zero-sign, clipping, two-replica score, reverse sign, paired weights and constant-pilot fixtures pass");
}
fn main() {
    let a: Vec<_> = std::env::args().collect();
    if a[1] == "audit" {
        checks();
        return;
    }
    let raw = Path::new(&a[2]);
    let n: usize = a[3].parse().unwrap();
    let c: usize = a[4].parse().unwrap();
    if a[1] == "marginal" {
        let m = center(raw, n, c);
        println!(
            "N22 marginal n={n} c={c}\nm {:.17e}\nu {:.17e}\nvs {:.17e}",
            m.m, m.u, m.vs
        );
        return;
    }
    let m = load_marg(Path::new(&a[5]), n, c);
    if a[1] == "fit" && c == 1 {
        fit(raw, n, m);
        return;
    }
    let f = load_fit(Path::new(&a[6]), n);
    match a[1].as_str() {
        "pilot" if c == 1 => pilot(raw, n, m, f),
        "haar" if c == 0 => report(raw, n, c, 8, m, f, true),
        "held" if c == 1 => {
            let b: usize = a[7].parse().unwrap();
            let ctl = std::fs::read_to_string(&a[8]).unwrap();
            assert!(ctl.starts_with(&format!("N22 Haar n={n} ")));
            report(raw, n, c, b, m, f, ctl.lines().last() == Some("HAAR PASS"));
        }
        _ => panic!("unknown stage"),
    }
}
