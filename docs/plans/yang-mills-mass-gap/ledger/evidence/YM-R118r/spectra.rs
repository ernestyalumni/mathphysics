// Positive spectra normalized to top eigenvalue one. A scale on the ordinary
// spectrum is represented by its log to avoid subtracting extensive log traces.
#[derive(Default)]
struct Maxima {
    cases: usize,
    ratio: f64,
    q: f64,
    i: u32,
}
impl Maxima {
    fn record(&mut self, ratio: f64, q: f64, i: u32) {
        self.cases += 1;
        if ratio > self.ratio {
            self.ratio = ratio;
            self.q = q;
            self.i = i;
        }
    }
}

fn tail_log(spectrum: &[f64], length: i32) -> f64 {
    spectrum[1..]
        .iter()
        .map(|v| v.powi(length))
        .sum::<f64>()
        .ln_1p()
}

fn sample(f: &[f64], g: &[f64], shift: f64, bins: &mut [Maxima; 4]) -> (f64, f64) {
    let delta = |l| l as f64 * shift + tail_log(f, l) - tail_log(g, l);
    let d2 = delta(2);
    let q = 2.0 * tail_log(f, 1) - tail_log(f, 2) + d2;
    let bin = if q <= 1.0 / 9.0 {
        0
    } else if q <= 0.16 {
        1
    } else if q < 2f64.ln() {
        2
    } else {
        3
    };
    let mut worst = 0.0f64;
    for i in 1..=12 {
        let l = 1 << i;
        let lhs = delta(l);
        assert!(lhs >= -1e-13 && delta(1) >= -1e-13);
        let ratio = lhs / ((l / 2) as f64 * (d2 + 0.3 * q * q));
        if bin <= 1 {
            assert!(ratio <= 1.0 + 1e-12);
        }
        bins[bin].record(ratio, q, i);
        worst = worst.max(ratio);
    }
    (q, worst)
}

fn r_of_q(q: f64) -> f64 {
    let y = q.exp_m1();
    y / (1.0 + (1.0 - y * y).sqrt())
}

struct Rng(u64);
impl Rng {
    fn unit(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / ((1u64 << 53) as f64)
    }
    fn spectrum(&mut self, degenerate: bool) -> Vec<f64> {
        let n = 1 + (5.0 * self.unit()) as usize;
        let mut v = vec![1.0];
        if degenerate {
            v.push(1.0);
        }
        for _ in 0..n {
            let x = 10.0f64.powf(-5.0 * self.unit() - 0.1);
            v.push(x);
            if self.unit() < 0.2 {
                v.push(x);
            }
        }
        v
    }
}

fn main() {
    let mut bins: [Maxima; 4] = Default::default();
    println!("extremal pair: Q max_ratio (i=1..12)");
    for target in [
        1e-5,
        0.05,
        1.0 / 9.0 - 1e-8,
        1.0 / 9.0 + 1e-8,
        0.16,
        0.17,
        0.20,
        0.50,
    ] {
        let r = r_of_q(target);
        let (q, ratio) = sample(&[1.0], &[1.0, r], r.ln_1p(), &mut bins);
        println!("{q:.12} {ratio:.12}");
    }
    for (f, g, shift) in [
        (vec![1.0], vec![1.0, 1.0], 2f64.ln()),
        (vec![1.0, 1.0], vec![1.0], 0.0),
        (vec![1.0, 1.0], vec![1.0, 1.0], 0.02),
    ] {
        let (q, ratio) = sample(&f, &g, shift, &mut bins);
        println!("degenerate {} {} {q:.12} {ratio:.12}", f.len(), g.len());
    }
    // At lengths >=4096 the twisted log trace per length is at most its
    // value at 4096 (monotonicity of finite-dimensional p-norms).
    let mut rng = Rng(118);
    for j in 0..20000 {
        let f = rng.spectrum(j % 17 == 0);
        let g = rng.spectrum(j % 19 == 0);
        let mut shift = tail_log(&g, 4096) / 4096.0;
        for i in 0..=12 {
            let l = 1 << i;
            shift = shift.max((tail_log(&g, l) - tail_log(&f, l)) / l as f64);
        }
        shift += rng.unit() * 0.00001;
        sample(&f, &g, shift, &mut bins);
    }
    for (j, b) in bins.iter().enumerate() {
        println!(
            "bin {j} comparisons {} max {:.12} Q {:.12} i {}",
            b.cases, b.ratio, b.q, b.i
        );
    }
    let mut lo = 0.16f64;
    let mut hi = 0.17f64;
    for _ in 0..48 {
        let q = (lo + hi) / 2.0;
        if r_of_q(q).powi(2).ln_1p() <= 0.3 * q * q {
            lo = q;
        } else {
            hi = q;
        }
    }
    println!("critical Q (bisection) {:.12}", (lo + hi) / 2.0);
}
