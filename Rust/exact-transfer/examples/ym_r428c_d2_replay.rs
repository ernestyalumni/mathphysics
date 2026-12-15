//! YM-R428c D2 independent replay (Claude), written from the note at 01b85110 without reading
//! the producer's or the second reader's code. Binary64 throughout; the decisions have margins of
//! about three percent, so this checks the arithmetic and the reviewer's reading of (2)-(9), and
//! not the rational rounding of the producer.
//!
//! Spatial graph: periodic side four, 64 vertices, 192 bonds, 384 arcs. Arc 2*bond+dir; bond
//! a*64+v; dir 0 runs v -> v+e_a and dir 1 runs back. A bond crosses seam a when v_a = 3.

const L: usize = 4;
const V: usize = 64;
const E: usize = 192;
const A: usize = 384;
const N: usize = 48;

fn h(b: f64) -> f64 { b * (48.0 + b * b) / (192.0 + 12.0 * b * b) }
fn vid(c: [usize; 3]) -> usize { c[0] + L * c[1] + L * L * c[2] }
fn coords(v: usize) -> [usize; 3] { [v % L, (v / L) % L, v / (L * L)] }

struct Graph { tail: Vec<usize>, head: Vec<usize>, succ: Vec<Vec<usize>>, seam: Vec<Option<usize>> }

fn graph() -> Graph {
    let mut tail = vec![0; A];
    let mut head = vec![0; A];
    let mut seam = vec![None; E];
    for a in 0..3 { for v in 0..V {
        let b = a * V + v;
        let mut c = coords(v);
        if c[a] == L - 1 { seam[b] = Some(a); }
        c[a] = (c[a] + 1) % L;
        let w = vid(c);
        tail[2 * b] = v; head[2 * b] = w;
        tail[2 * b + 1] = w; head[2 * b + 1] = v;
    } }
    let mut out = vec![vec![]; V];
    for arc in 0..A { out[tail[arc]].push(arc); }
    let succ = (0..A).map(|arc| out[head[arc]].iter().copied().filter(|&b| b != (arc ^ 1)).collect()).collect();
    Graph { tail, head, succ, seam }
}

fn mul(p: &[f64], q: &[f64]) -> Vec<f64> {
    let mut r = vec![0.0; N + 1];
    for i in 0..=N { if p[i] == 0.0 { continue; } for j in 0..=N - i { r[i + j] += p[i] * q[j]; } }
    r
}

/// Coefficient tables after the flux transform: z[n][f], ie[n][f] (bond e0) and hed[d][n][f].
struct Moments { z: Vec<[f64; 8]>, ie: Vec<[f64; 8]>, hed: Vec<Vec<[f64; 8]>> }

fn moments(g: &Graph) -> Moments {
    let e0 = 0usize; // bond (direction 0, vertex 0)
    let e0_arcs = [2 * e0, 2 * e0 + 1];
    let mut zw = vec![vec![0.0; N + 1]; 8];
    let mut iw = vec![vec![0.0; N + 1]; 8];
    let mut hw = vec![vec![vec![0.0; N + 1]; 8]; E];
    for w in 0..8usize {
        let s: Vec<f64> = (0..A).map(|arc| match g.seam[arc / 2] { Some(a) if (w >> a) & 1 == 1 => -1.0, _ => 1.0 }).collect();
        let mut diag = vec![vec![0.0; N + 1]; A];          // (B_s^j)_{gg}
        let mut col = vec![[vec![0.0; N + 1], vec![0.0; N + 1]]; A]; // (B_s^j)_{g, alpha}, alpha in e0
        let mut rows = [vec![vec![0.0; A]; N + 1], vec![vec![0.0; A]; N + 1]]; // (B_s^j)_{alpha, .}
        for start in 0..A {
            let mut r = vec![0.0; A];
            r[start] = 1.0;
            for j in 1..=N {
                let mut nr = vec![0.0; A];
                for gamma in 0..A { let v = r[gamma]; if v == 0.0 { continue; } for &beta in &g.succ[gamma] { nr[beta] += v * s[beta]; } }
                r = nr;
                diag[start][j] = r[start];
                col[start][0][j] = r[e0_arcs[0]];
                col[start][1][j] = r[e0_arcs[1]];
                for (k, &al) in e0_arcs.iter().enumerate() { if start == al { rows[k][j] = r.clone(); } }
            }
        }
        // Z_w by n Z_n = sum_j 2 Tr(B_s^j) Z_{n-j}
        let tr: Vec<f64> = (0..=N).map(|j| (0..A).map(|a| diag[a][j]).sum()).collect();
        let mut z = vec![0.0; N + 1];
        z[0] = 1.0;
        for n in 1..=N { z[n] = (1..=n).map(|j| 2.0 * tr[j] * z[n - j]).sum::<f64>() / n as f64; }
        let u = |d: usize| -> Vec<f64> { (0..=N).map(|j| 2.0 * (diag[2 * d][j] + diag[2 * d + 1][j])).collect() };
        let ue0 = u(e0);
        iw[w] = mul(&z, &ue0);
        for d in 0..E {
            let ud = u(d);
            let mut inner = mul(&ue0, &ud);
            for n in 2..=N { for j in 1..n { for k in 0..2 { for gamma in [2 * d, 2 * d + 1] {
                inner[n] += 2.0 * rows[k][j][gamma] * col[gamma][k][n - j];
            } } } }
            hw[d][w] = mul(&z, &inner);
        }
        zw[w] = z;
    }
    let tf = |series: &Vec<Vec<f64>>| -> Vec<[f64; 8]> {
        (0..=N).map(|n| { let mut o = [0.0; 8]; for f in 0..8usize { for w in 0..8usize { let sg = if (f & w).count_ones() % 2 == 0 { 1.0 } else { -1.0 }; o[f] += sg * series[w][n] / 8.0; } } o }).collect()
    };
    let _ = &g.tail; let _ = &g.head;
    Moments { z: tf(&zw), ie: tf(&iw), hed: (0..E).map(|d| tf(&hw[d])).collect() }
}

/// T, L, J of (7) for degrees (n, m) over the flux set `fs`.
fn tlj(mo: &Moments, n: usize, m: usize, fs: &[usize]) -> (f64, f64, f64) {
    let e = E as f64;
    let mut t = 0.0; let mut l = 0.0; let mut j = 0.0;
    for &f in fs {
        t += mo.z[n][f] * mo.z[m][f];
        l += e * mo.ie[n][f] * mo.ie[m][f];
        let mut jj = 0.0;
        for d in 0..E { jj += mo.hed[d][n][f] * mo.hed[d][m][f]; }
        jj += mo.hed[0][n][f] * mo.ie[m][f] + mo.ie[n][f] * mo.hed[0][m][f];
        j += e * jj;
    }
    (t, l, j)
}

/// The sum (8) for a nondecreasing cost c on 0..=hmax.
fn moment_sum(t: f64, l: f64, j: f64, hmax: usize, c: &dyn Fn(usize) -> f64) -> f64 {
    let ui = |i: usize| -> f64 {
        if i == 0 { t } else if i == 1 { t.min(l) } else if i <= hmax { t.min(l / i as f64).min(j / (i * (i - 1)) as f64) } else { 0.0 }
    };
    (0..=hmax).map(|i| (ui(i) - ui(i + 1)) * c(i)).sum()
}

fn logdet0(x: f64) -> f64 {
    let mut ld = (E - V) as f64 * (1.0 - x * x).ln();
    for k0 in 0..L { for k1 in 0..L { for k2 in 0..L {
        let lam: f64 = [k0, k1, k2].iter().map(|&k| 2.0 * (2.0 * std::f64::consts::PI * k as f64 / L as f64).cos()).sum();
        ld += (1.0 - x * lam + 5.0 * x * x).ln();
    } } }
    ld
}

struct Terms { ll: f64, ph: f64, wh: f64, hh: f64, rem: f64 }

fn cost(mo: &Moments, b: f64) -> (f64, Terms) {
    let x = h(b); let r = h(4.0 * b); let y = h(3.0 * b); let u = 4.0 * b * r / 6.0;
    let delta = |jfree: i32| -> f64 { let c = y.powi(jfree); let z = x * c; let q = (1.0 - z).powi(3); (2.0 * c + 2.0 * x * (1.0 - q)) / (2.0 * q - 1.0 - z) };
    let (d1, d2, d3, d4) = (delta(1), delta(2), delta(3), delta(4));
    assert!(5.0 * x < 1.0 && r < 1.0 && y < 1.0);
    let vs = 1.0 + 3.0 * u + d4 * d4;
    assert!(vs <= 4.0);
    let c0 = (1.0 + 3.0 * u.powi(4)).powi(2);
    let ll = x.powi(8) * (192.0 * vs * vs + 2304.0 * vs * d3 * d3 + 34368.0 * vs * d4 * d4
        + 48.0 * c0 + 192.0 * c0.min(16.0 * r.powi(8)) + 528.0 * c0.min(16.0 * r.powi(16)));
    let ceil4 = |v: i64| -> i32 { if v <= 0 { 0 } else { ((v + 3) / 4) as i32 } };
    let mut ph = 0.0; let mut wh = 0.0; let mut hh = 0.0;
    let nonneutral = [1usize, 2, 3, 4, 5, 6, 7];
    let all = [0usize, 1, 2, 3, 4, 5, 6, 7];
    for m in (6..=N).step_by(2) {
        let (t, l, j) = tlj(mo, 4, m, &[0]);
        let cpl = |o: usize| -> f64 {
            let first = vs * r.powi(2 * ceil4(m as i64 - o as i64));
            let v = if o < 4 { let dd = [d4, d3, d2, d1][o]; first.min(dd * dd) } else { first };
            v / 4.0
        };
        ph += x.powi((4 + m) as i32) * moment_sum(t, l, j, m, &cpl);
        let (t, l, j) = tlj(mo, 4, m, &nonneutral);
        let cun = |o: usize| -> f64 { r.powi(2 * ceil4(4 + m as i64 - 2 * o as i64)) };
        wh += x.powi((4 + m) as i32) * moment_sum(t, l, j, (4 + m) / 2, &cun);
        for n in (6..=N).step_by(2) {
            let (t, l, j) = tlj(mo, n, m, &all);
            let cun = |o: usize| -> f64 { r.powi(2 * ceil4((n + m) as i64 - 2 * o as i64)) };
            hh += x.powi((n + m) as i32) * moment_sum(t, l, j, (n + m) / 2, &cun);
        }
    }
    let f: f64 = (4..=N).map(|n| mo.z[n].iter().sum::<f64>() * x.powi(n as i32)).sum();
    let rinf = (-2.0 * logdet0(x)).exp() - 1.0 - f;
    let rem = 2.0 * f * rinf + rinf * rinf;
    let c = 2.0 * (ll + 2.0 * ph + 2.0 * wh + hh + rem);
    (c, Terms { ll, ph: 2.0 * ph, wh: 2.0 * wh, hh, rem })
}

fn main() {
    println!("YM-R428c D2 independent replay (Claude; from the note at 01b85110; binary64)");
    let g = graph();
    let mo = moments(&g);
    // sanity identities
    let e = E as f64;
    let mut worst: f64 = 0.0;
    for n in (4..=N).step_by(2) {
        let tot: f64 = mo.z[n].iter().sum();
        let it: f64 = mo.ie[n].iter().sum();
        worst = worst.max((e * it - n as f64 * tot).abs() / (n as f64 * tot));
        worst = worst.max((e * mo.ie[n][0] - n as f64 * mo.z[n][0]).abs() / (n as f64 * mo.z[n][0]));
        for f in 0..8 { let hs: f64 = (0..E).map(|d| mo.hed[d][n][f]).sum(); worst = worst.max((hs - (n as f64 - 1.0) * mo.ie[n][f]).abs() / ((n as f64 - 1.0) * mo.ie[n][f]).max(1.0)); }
    }
    println!("identities sum_e I = n z, neutral sum_e I = n z, sum_d H_ed = (n-1) I_e: worst relative error {worst:.1e}");
    println!("degree 4: z by flux {:?}", mo.z[4]);
    let odd: f64 = (1..=N).step_by(2).map(|n| mo.z[n].iter().map(|v| v.abs()).sum::<f64>()).sum();
    println!("odd degrees: total |z| {odd:.1e}");
    for (b, claim) in [(0.545, Some(0.000885137887822)), (0.600, None), (0.642, Some(0.012142285026991)), (0.643, Some(0.012525581423759)), (0.659, Some(0.021667283849994)), (0.660, Some(0.022516889209293))] {
        let (c, t) = cost(&mo, b);
        match claim {
            Some(v) => println!("beta {b:.3}: C = {c:.15} (note {v:.15}, rel diff {:.1e}); below 1/80: {}, below 1/45: {}", (c - v).abs() / v, c < 1.0 / 80.0, c < 1.0 / 45.0),
            None => println!("beta {b:.3}: C = {c:.15}; LL {:.15} 2PH {:.15} 2WH {:.15} HH {:.15} rem {:.15}", t.ll, t.ph, t.wh, t.hh, t.rem),
        }
    }
    for thr in [1.0 / 80.0, 1.0 / 45.0] {
        let last = (550..=700).map(|k| k as f64 / 1000.0).take_while(|&b| cost(&mo, b).0 < thr).last().unwrap();
        println!("scan threshold {thr:.6}: last passing grid beta {last:.3}");
    }
}
