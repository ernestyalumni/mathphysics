//! YM-W5r (Claude): exact check of the local-oscillation growth bound of
//! YM-W5 (reviewed commit 635c0658), Section 4.2, equation (5), in the
//! one-dimensional analog: a periodic Ising chain with block heat-bath
//! cube dynamics T_tau = exp(-tau A), A = n^{-1} sum_x (I - P_x).
//! Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-W5r-claude/registration.md.
//! Standard library only.

const L: usize = 12;

fn spin(s: usize, i: usize) -> f64 {
    if (s >> (i % L)) & 1 == 1 {
        1.0
    } else {
        -1.0
    }
}

struct Model {
    n: usize,
    j: f64,
}

impl Model {
    fn block(&self, x: usize) -> Vec<usize> {
        (0..self.n).map(|i| (x + i) % L).collect()
    }
    /// P_x h at every configuration
    fn p(&self, x: usize, h: &[f64]) -> Vec<f64> {
        let blk = self.block(x);
        let mask: usize = blk.iter().map(|&i| 1usize << i).sum();
        let left = (x + L - 1) % L;
        let right = (x + self.n) % L;
        // block heat-bath weights, indexed by (left spin bit, right spin bit, block bits)
        let bs = |b: usize, k: usize| if (b >> k) & 1 == 1 { 1.0 } else { -1.0 };
        let mut wt = vec![0.0f64; 4 << self.n];
        for lb in 0..2usize {
            for rb in 0..2usize {
                for b in 0..(1usize << self.n) {
                    let (sl, sr) = (if lb == 1 { 1.0 } else { -1.0 }, if rb == 1 { 1.0 } else { -1.0 });
                    let mut e = sl * bs(b, 0) + bs(b, self.n - 1) * sr;
                    for k in 0..self.n - 1 {
                        e += bs(b, k) * bs(b, k + 1);
                    }
                    wt[((lb * 2 + rb) << self.n) + b] = (self.j * e).exp();
                }
            }
        }
        let mut out = vec![0.0; 1 << L];
        for s in 0..(1usize << L) {
            let base = s & !mask;
            let (lb, rb) = ((s >> left) & 1, (s >> right) & 1);
            let mut num = 0.0;
            let mut den = 0.0;
            for b in 0..(1usize << self.n) {
                let mut t = base;
                for (k, &i) in blk.iter().enumerate() {
                    if (b >> k) & 1 == 1 {
                        t |= 1 << i;
                    }
                }
                let w = wt[((lb * 2 + rb) << self.n) + b];
                num += w * h[t];
                den += w;
            }
            out[s] = num / den;
        }
        out
    }
    fn apply_a(&self, h: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; 1 << L];
        for x in 0..L {
            let ph = self.p(x, h);
            for s in 0..(1usize << L) {
                out[s] += (h[s] - ph[s]) / self.n as f64;
            }
        }
        out
    }
    /// h <- exp(-dt A) h by Taylor steps with step * ||A|| <= 1/4
    fn evolve(&self, h: &mut Vec<f64>, dt: f64) {
        if dt <= 0.0 {
            return;
        }
        let norm_a = 2.0 * L as f64 / self.n as f64;
        let steps = ((dt * norm_a) / 0.25).ceil().max(1.0) as usize;
        let d = dt / steps as f64;
        for _ in 0..steps {
            let mut term = h.clone();
            let mut acc = h.clone();
            for k in 1..=16 {
                let at = self.apply_a(&term);
                for s in 0..(1usize << L) {
                    term[s] = -d * at[s] / k as f64;
                    acc[s] += term[s];
                }
            }
            *h = acc;
        }
    }
    /// osc_x(h): sup over configurations equal outside V_x
    fn osc_x(&self, x: usize, h: &[f64]) -> f64 {
        let blk = self.block(x);
        let mask: usize = blk.iter().map(|&i| 1usize << i).sum();
        let mut worst: f64 = 0.0;
        for s in 0..(1usize << L) {
            if s & mask != 0 {
                continue;
            }
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for b in 0..(1usize << self.n) {
                let mut t = s;
                for (k, &i) in blk.iter().enumerate() {
                    if (b >> k) & 1 == 1 {
                        t |= 1 << i;
                    }
                }
                lo = lo.min(h[t]);
                hi = hi.max(h[t]);
            }
            worst = worst.max(hi - lo);
        }
        worst
    }
    /// y -> z iff V_y meets the exterior neighborhood {z-1, z+n} of V_z
    fn dep(&self) -> Vec<Vec<bool>> {
        let mut m = vec![vec![false; L]; L];
        for y in 0..L {
            let vy = self.block(y);
            for z in 0..L {
                let nb = [(z + L - 1) % L, (z + self.n) % L];
                m[y][z] = vy.iter().any(|i| nb.contains(i));
            }
        }
        m
    }
}

fn main() {
    let taus = [0.0, 0.1, 0.2, 0.5, 1.0, 2.0, 4.0];
    let (mut p1_worst, mut p2_worst, mut p2b_worst, mut t0_eq) = (f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY, 0.0f64);
    let mut j0_check: f64 = 0.0;
    println!("YM-W5r exact local-oscillation check: periodic Ising chain L={}", L);
    println!("{:>2} {:>4} {:>10} {:>5} {:>12} {:>12} {:>12} {:>10} {:>12}", "n", "J", "f", "tau", "J_n(T f)", "B1", "B2", "J_n/B2", "P1 slack");
    for n in 1..=3usize {
        for &j in [0.0, 0.5, 1.0, 2.0].iter() {
            let model = Model { n, j };
            let m = model.dep();
            let qn_n = (0..L).map(|z| (0..L).filter(|&y| m[y][z]).count()).max().unwrap();
            assert_eq!(qn_n, 2 * n, "predecessor count");
            let qn = qn_n as f64 / n as f64;
            for (fname, sset) in [("sigma0", vec![0usize]), ("sigma0s1", vec![0usize, 1])].iter() {
                let mut h: Vec<f64> = (0..(1usize << L)).map(|s| sset.iter().map(|&i| spin(s, i)).product()).collect();
                let osc_f = 2.0;
                let zset: Vec<bool> = (0..L).map(|x| model.block(x).iter().any(|i| sset.contains(i))).collect();
                let zcount = zset.iter().filter(|&&b| b).count() as f64;
                // path counts N_m(x) = (M^m 1_Z)(x), m = 0..MMAX
                const MMAX: usize = 160;
                let mut counts = vec![vec![0.0f64; L]; MMAX + 1];
                for x in 0..L {
                    counts[0][x] = if zset[x] { 1.0 } else { 0.0 };
                }
                for mm in 1..=MMAX {
                    for x in 0..L {
                        counts[mm][x] = (0..L).filter(|&y| m[x][y]).map(|y| counts[mm - 1][y]).sum();
                    }
                }
                let mut cur = 0.0;
                for &tau in taus.iter() {
                    model.evolve(&mut h, tau - cur);
                    cur = tau;
                    let mut jn = 0.0;
                    let mut b1 = 0.0;
                    let mut slack = f64::NEG_INFINITY;
                    for x in 0..L {
                        let mut ax = counts[0][x];
                        let mut c = 1.0;
                        for mm in 1..=MMAX {
                            c *= (tau / n as f64) / mm as f64;
                            ax += c * counts[mm][x];
                        }
                        let ox = model.osc_x(x, &h);
                        jn += ox * ox / n as f64;
                        let mx = ax.min(1.0);
                        b1 += osc_f * osc_f * mx * mx / n as f64;
                        slack = slack.max(ox - osc_f * mx);
                    }
                    let b2 = (zcount / n as f64) * (qn * tau).exp() * osc_f * osc_f;
                    p1_worst = p1_worst.max(slack);
                    p2_worst = p2_worst.max(jn - b1);
                    p2b_worst = p2b_worst.max(b1 - b2);
                    if tau == 0.0 {
                        t0_eq = t0_eq.max((jn - b1).abs());
                    }
                    if j == 0.0 && *fname == "sigma0" {
                        j0_check = j0_check.max((jn - 4.0 * (-2.0 * tau).exp()).abs());
                    }
                    println!("{:>2} {:>4.1} {:>10} {:>5.1} {:>12.6e} {:>12.6e} {:>12.6e} {:>10.3e} {:>+12.3e}", n, j, fname, tau, jn, b1, b2, jn / b2, slack);
                }
            }
        }
    }
    println!();
    println!("validation J=0, f=sigma0: max |J_n - 4 exp(-2 tau)| = {:.2e}", j0_check);
    println!("P1 pointwise osc_x(T f) - osc(f) min(1,a_x): max {:.3e} -> {}", p1_worst, if p1_worst <= 1e-10 { "PASS" } else { "FAIL" });
    println!("P2 J_n - B1: max {:.3e}; B1 - B2: max {:.3e}; |J_n - B1| at tau=0: {:.2e} -> {}", p2_worst, p2b_worst, t0_eq,
        if p2_worst <= 1e-10 && p2b_worst <= 1e-10 && t0_eq <= 1e-10 { "PASS" } else { "FAIL" });
}
