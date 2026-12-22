//! YM-N41F11y: exact comparisons behind YM-N41F11, recomputed.
//!
//! Every quantity is an exact rational, or an integer multiple of 1/ONE with
//! rounding in the stated direction. Panics on the first false comparison of
//! section A; prints the values that the note quotes.
use num_bigint::BigInt;
use num_rational::BigRational as Q;
use num_traits::{One, Signed, ToPrimitive, Zero};

fn q(n: i64, d: i64) -> Q {
    Q::new(BigInt::from(n), BigInt::from(d))
}
/// Terminating decimal, exactly.
fn dec(s: &str) -> Q {
    let (a, b) = s.split_once('.').unwrap_or((s, ""));
    let digits: BigInt = format!("{a}{b}").parse().unwrap();
    Q::new(digits, BigInt::from(10).pow(b.len() as u32))
}
fn f(x: &Q) -> f64 {
    let s = BigInt::from(10).pow(25);
    (x * Q::from(s)).round().to_integer().to_f64().unwrap() / 1e25
}
fn pow(x: &Q, n: u32) -> Q {
    (0..n).fold(Q::one(), |a, _| a * x)
}
fn check(name: &str, ok: bool) {
    println!("{} {name}", if ok { "ok  " } else { "FAIL" });
    assert!(ok, "{name}");
}
fn grid() -> BigInt {
    BigInt::from(10).pow(40)
}
fn up(x: &Q) -> Q {
    Q::new((x * Q::from(grid())).ceil().to_integer(), grid())
}
fn down(x: &Q) -> Q {
    Q::new((x * Q::from(grid())).floor().to_integer(), grid())
}
fn sqrt_up(x: &Q) -> Q {
    let g = grid();
    let n = (x * Q::from(&g * &g)).ceil().to_integer();
    Q::new(n.sqrt() + 1, g)
}

/// Lower and upper bounds of S_n = sum_k x^(n+2k)/(k!(n+k+1)!).
fn series(n: u32, x: &Q) -> (Q, Q) {
    let w = x * x;
    let mut term = pow(x, n);
    for k in 1..=n + 1 {
        term /= Q::from(BigInt::from(k));
    }
    let mut sum = term.clone();
    let last = 30u32;
    for k in 1..=last {
        term = term * &w / Q::from(BigInt::from(k * (k + n + 1)));
        sum += &term;
    }
    let next = &term * &w / Q::from(BigInt::from((last + 1) * (last + n + 2)));
    let ratio = &w / Q::from(BigInt::from((last + 2) * (last + n + 3)));
    let hi = &sum + next / (Q::one() - ratio);
    (sum, hi)
}
/// Directed alpha_n for n < count.
fn alphas(x: &Q, count: u32) -> Vec<(Q, Q)> {
    let (l0, h0) = series(0, x);
    (0..count)
        .map(|n| {
            if n == 0 {
                return (Q::one(), Q::one());
            }
            let (l, h) = series(n, x);
            (down(&(l / &h0)), up(&(h / &l0)))
        })
        .collect()
}
fn fusion(n: usize, m: usize) -> impl Iterator<Item = usize> {
    (n.abs_diff(m)..=n + m).step_by(2)
}
fn d(n: usize) -> Q {
    Q::from(BigInt::from(n as u64 + 1))
}

/// C0r at K = 2: upper bounds of sqrt(B_TT) and m_T, infinite tail included.
fn tail(al: &[(Q, Q)], cap: usize, top: usize) -> (Q, Q) {
    let a = |n: usize| &al[n].1;
    let w: Vec<Q> = (0..=top).map(|n| up(&(d(n) * a(n) * a(n)))).collect();
    let r: Vec<Vec<Q>> = (0..=top)
        .map(|n| {
            (0..=top)
                .map(|m| sqrt_up(&(fusion(n, m).map(|j| d(j) * a(j) * a(j)).sum::<Q>() / (d(n) * d(m)))))
                .collect()
        })
        .collect();
    let g: Vec<Vec<Q>> =
        (0..=top).map(|n| (0..=top).map(|m| up(&fusion(n, m).map(|j| d(j) * a(j)).sum::<Q>())).collect()).collect();
    let mut labels = Vec::new();
    for x in 0..=top {
        for y in 0..=top {
            for z in 0..=top {
                if x.max(y).max(z) > cap {
                    let gamma = up(&(&w[x] * &w[y] * &w[z] * &r[x][z] * &r[y][z]));
                    labels.push((x, y, z, gamma));
                }
            }
        }
    }
    let int = |v: &Q| (v * Q::from(grid())).to_integer();
    let gi: Vec<Vec<BigInt>> = g.iter().map(|row| row.iter().map(int).collect()).collect();
    let li: Vec<BigInt> = labels.iter().map(|l| int(&l.3)).collect();
    let (one, mut b) = (grid(), BigInt::zero());
    for (i, l) in labels.iter().enumerate() {
        for (j, m) in labels.iter().enumerate() {
            if j > i {
                break;
            }
            let mut t = &li[i] * &li[j] / &one + 1;
            for (s, u) in [(l.0, m.0), (l.1, m.1), (l.2, m.2)] {
                t = t * &gi[s][u] / &one + 1;
            }
            b += if i == j { t } else { t * 2 };
        }
    }
    // Labels above `top`: ||F_l|| <= product of w_n d_n; alpha_n <= x^n/(n+1)!.
    let x = q(11949, 10000);
    let mut term = pow(&x, top as u32 + 1);
    for k in 1..=top as u32 + 2 {
        term /= Q::from(BigInt::from(k));
    }
    let first = d(top + 1) * d(top + 1) * &term * &term;
    let far = first * q(11, 10);
    let sigma = (0..=top).map(|n| &w[n] * d(n)).sum::<Q>() + &far;
    let rest = q(3, 1) * &far * &sigma * &sigma;
    let h = sqrt_up(&Q::new(b, one)) + &rest;
    let m = labels.iter().map(|l| &l.3 * d(l.0) * a(l.0) * d(l.1) * a(l.1) * d(l.2) * a(l.2)).sum::<Q>() + &rest;
    println!("     B_TT tail beyond label {top}: at most {:.3e}", f(&rest));
    (h, m)
}

fn section_constants(al: &[(Q, Q)]) {
    println!("A. C0r, C0s, C0u, D1, F11, N38k");
    let (h, m) = tail(al, 2, 7);
    println!("     h = sqrt(B_TT) <= {:.9}   m_T <= {:.9}", f(&h), f(&m));
    let (h0, m0, l) = (dec(".002078"), dec(".000424"), dec(".56"));
    check("h < .002078", h < h0);
    check("m_T < .000424", m < m0);
    let g = Q::one() + &m0 / &l;
    let e = q(5, 24);
    let u_star = dec(".075");
    let target = &e * pow(&(Q::one() - &u_star), 2);
    check("(5/24)(1-.075)^2 = 1369/7680", target == q(1369, 7680));
    check("1.659^2 > 2.75", pow(&dec("1.659"), 2) > dec("2.75"));
    check(".6^2 > 1/3", pow(&dec(".6"), 2) > q(1, 3));
    for (name, bound, root, factor, stated) in [
        ("u", ".074", ".272030", "0", ".075"),
        ("ell", ".245", ".494975", "1", ".25"),
        ("S", ".171", ".413522", "1.659", ".176393"),
    ] {
        check(&format!("{name}: {root}^2 >= {bound}"), pow(&dec(root), 2) >= dec(bound));
        let err = if name == "u" { m0.clone() } else { dec(factor) * &h0 };
        let v = pow(&(&g * dec(root) + err / &l), 2);
        println!("     {name}: propagated {:.12} against {stated}; margin {:.3e}", f(&v), f(&(dec(stated) - &v)));
        check(&format!("{name}: propagated < {stated}"), v < dec(stated));
        // The same with the sharper constants found above and an exact root.
        let err = match name {
            "u" => m.clone(),
            "ell" => h.clone(),
            _ => sqrt_up(&dec("2.75")) * &h,
        };
        let sharp = pow(&((Q::one() + &m / &l) * sqrt_up(&dec(bound)) + err / &l), 2);
        println!("     {name}: with the constants of this program {:.12}", f(&sharp));
        check(&format!("{name}: sharper value < {stated}"), sharp < dec(stated));
    }
    check(".176393 < 1369/7680", dec(".176393") < q(1369, 7680));
    let ej = dec(".176393") / pow(&dec(".925"), 2);
    check("e_join = 176393/855625 < 5/24", ej == q(176393, 855625) && ej < e);
    println!("     e_join bound {:.9}", f(&ej));
    let thr = |e: &Q| e / (Q::one() - q(3, 1) * e + e * e);
    check("threshold = 150926260625/310429849199 < 49/100", thr(&ej) == q(150926260625, 310429849199) && thr(&ej) < q(49, 100));
    check("threshold at 5/24 = 120/241 < 1/2", thr(&e) == q(120, 241));
    check("5/24 <= (5-sqrt 21)/2", { let t = q(5, 1) - q(2, 1) * &e; t.is_positive() && &t * &t >= q(21, 1) });
    // C0u weights against the raw identity, as linear forms in
    // (Z,U,V,U0,V0)/M^2 and 1.
    let form = |c: [&str; 4]| -> Vec<Q> {
        // weights on e0, e-e0, w0, w-w0
        let [a, b, c0, dd] = c.map(dec);
        let (e0, e1, w0, w1) = (&a - &b, b, &c0 - &dd, dd);
        // e0 = U0-1, e = U-1, w0 = V0-U0-Z+1, w = V-U-Z+1
        vec![-&w0 - &w1, &e1 - &w1, w1.clone(), &e0 - &w0, w0.clone(), -&e0 - &e1 + &w0 + &w1]
    };
    check("ell = .6V + .4V0 - Z", form(["1", ".6", "1", ".6"]) == ["-1", "0", ".6", "0", ".4", "0"].map(neg_dec).to_vec());
    check("S = 1.75U0 + .85V0 + .15V - Z - 1.75", form(["2.75", ".15", "1", ".15"]) == ["-1", "0", ".15", "1.75", ".85", "-1.75"].map(neg_dec).to_vec());
    check("S weights from 2((1+1/4)e0 + 5(.075)w0) + .25 ell",
        dec("2.5") + dec(".25") == dec("2.75") && q(10, 1) * &u_star + dec(".25") == Q::one() && dec(".25") * dec(".6") == dec(".15"));
    // D1
    let delta = q(2, 1) / Q::from(BigInt::from(10).pow(20));
    let p: Q = (0..al.len()).map(|n| pow(&(d(n) * &al[n].1), 2)).sum();
    println!("     sup |p| <= {:.6}", f(&p));
    check("sup |p| < 5/2 (labels below 24; the rest is below 1e-20)", p < q(5, 2) - q(1, 1000));
    check("sum_{1..40} d_n^2 < 155^2", (1..=40).map(|n| (n + 1) * (n + 1)).sum::<i64>() < 155 * 155);
    let r5 = q(180, 1) * &delta;
    let eps = q(6, 1) * &r5 * pow(&q(5, 2), 5) + pow(&q(5, 2), 6) * (pow(&(Q::one() + q(155, 1) * &delta), 11) - Q::one());
    println!("     epsilon_1 = {:.4e}", f(&(&eps * Q::from(BigInt::from(10).pow(14)))) * 1e-14);
    check("epsilon_1 < 2e-14", eps < q(2, 1) / Q::from(BigInt::from(10).pow(14)));
    check("M_K - 2 epsilon >= .559576 - 4e-14 > 0", (&l - &m0).is_positive());
    check("leaf count 2590 x 66825 = 173076750", 2590 * 66825 == 173076750 && 9 * 45 * 165 == 66825 && 910 + 840 + 840 == 2590);
}
fn neg_dec(s: &str) -> Q {
    s.strip_prefix('-').map_or_else(|| dec(s), |t| -dec(t))
}

fn fact(n: i64) -> Q {
    Q::from((1..=n).fold(BigInt::one(), |a, k| a * k))
}
/// Square of the 6j symbol {a b c; e f g} with doubled arguments.
fn six_j_squared(a: i64, b: i64, c: i64, e: i64, g: i64, h: i64) -> Q {
    let tri = |x: i64, y: i64, z: i64| fact((x + y - z) / 2) * fact((x - y + z) / 2) * fact((y + z - x) / 2) / fact((x + y + z) / 2 + 1);
    let t = [a + b + c, a + g + h, e + b + h, e + g + c].map(|v| v / 2);
    let s = [a + b + e + g, b + c + g + h, c + a + h + e].map(|v| v / 2);
    let mut sum = Q::zero();
    for z in *t.iter().max().unwrap()..=*s.iter().min().unwrap() {
        let den = t.iter().map(|v| fact(z - v)).chain(s.iter().map(|v| fact(v - z))).fold(Q::one(), |x, y| x * y);
        let v = fact(z + 1) / den;
        sum += if z % 2 == 0 { v } else { -v };
    }
    &sum * &sum * tri(a, b, c) * tri(a, g, h) * tri(e, b, h) * tri(e, g, c)
}
fn section_floor(al: &[(Q, Q)]) {
    println!("F. Closed-corner mean from K4 spin networks, no Gram table");
    // Edges 01 02 03 (length 1), 12 13 23 (length 2).
    let edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
    let vertex: Vec<Vec<usize>> = (0..4).map(|v| (0..6).filter(|&e| edges[e].0 == v || edges[e].1 == v).collect()).collect();
    let mut trees = Vec::new();
    for i in 0..6 {
        for j in i + 1..6 {
            for k in j + 1..6 {
                let mut comp = [0, 1, 2, 3];
                for e in [i, j, k] {
                    let (a, b) = (comp[edges[e].0], comp[edges[e].1]);
                    comp.iter_mut().for_each(|c| if *c == a { *c = b });
                }
                if comp.iter().all(|&c| c == comp[0]) {
                    trees.push([i, j, k]);
                }
            }
        }
    }
    check("16 spanning trees", trees.len() == 16);
    let (mut inner, mut outer, mut count) = (Q::zero(), Q::zero(), 0);
    for code in 1..6usize.pow(6) {
        let n: Vec<usize> = (0..6).map(|e| code / 6usize.pow(e as u32) % 6).collect();
        if vertex.iter().any(|v| {
            let s: usize = v.iter().map(|&e| n[e]).sum();
            s % 2 == 1 || v.iter().any(|&e| 2 * n[e] > s)
        }) {
            continue;
        }
        let dims: Vec<i64> = n.iter().map(|&t| t as i64 + 1).collect();
        let all: i64 = dims.iter().product();
        let tree = trees.iter().map(|t| (0..6).filter(|e| !t.contains(e)).map(|e| dims[e]).product::<i64>().pow(2)).min().unwrap();
        // |phi(1)|^2 = prod d_e {01 02 03; 23 13 12}^2, sup |phi|^2 <= min(...).
        let j = six_j_squared(n[0] as i64, n[1] as i64, n[2] as i64, n[5] as i64, n[4] as i64, n[3] as i64);
        let amp = sqrt_up(&(j * Q::from(BigInt::from(all)) * Q::from(BigInt::from(all.min(tree)))));
        let c = (0..6).fold(amp, |acc, e| acc * pow(&al[n[e]].1, if e < 3 { 1 } else { 3 }));
        if n.iter().max().unwrap() <= &2 {
            inner += c;
            count += 1;
        } else {
            outer += c;
        }
    }
    // Labels above 5: separable majorant with prod d_e^2 and every constraint dropped.
    let ratio = |p: u32| -> Q {
        let s: Q = (0..al.len()).map(|n| pow(&d(n), 2) * pow(&al[n].1, p)).sum();
        s
    };
    let mark = |p: u32| -> Q { (6..al.len()).map(|n| pow(&d(n), 2) * pow(&al[n].1, p)).sum() };
    let far = q(3, 1) * mark(1) * pow(&ratio(1), 2) * pow(&ratio(3), 3) + q(3, 1) * mark(3) * pow(&ratio(1), 3) * pow(&ratio(3), 2);
    println!("     {count} nonconstant labels to 2: departure {:.9}; labels 3..5: {:.9}; beyond 5: {:.3e}", f(&inner), f(&outer), f(&far));
    let floor = Q::one() - &inner - &outer - &far;
    println!("     mean floor of this program {:.9}", f(&floor));
    let table = Q::new("85059860288071565772419".parse().unwrap(), "151115727451828646838272".parse().unwrap());
    let delta = Q::new("8601836976538295512791".parse().unwrap(), "1208925819614629174706176".parse().unwrap());
    println!("     row-control.csv line 50: mean_lo {:.9}, mean_lo + delta {:.9}; 1 - departure {:.9}", f(&table), f(&(&table + &delta)), f(&(Q::one() - &inner)));
    check("row-control mean_lo > 14/25", table > q(14, 25));
    check("table and this program agree on the retained labels to 1e-9", ((&table + &delta) - (Q::one() - &inner)).abs() < q(1, 1_000_000_000));
    check("mean floor of this program > 14/25", floor > q(14, 25));
}

fn section_trace() {
    println!("A(9)-(10). Trace of D on the joined graph, rim twice-spins at most 1");
    // Spin networks: sum of alpha^length M0 M1 over labels, against the class
    // integral of (10): int dr E_g prod_C E_{n2,n3} prod_rims alpha^2 chi chi.
    let x = 1.1949f64;
    let ser = |n: usize| {
        let mut t = x.powi(n as i32) / (1..=n + 1).map(|k| k as f64).product::<f64>();
        let mut s = t;
        for k in 1..40 {
            t *= x * x / (k * (k + n + 1)) as f64;
            s += t;
        }
        s
    };
    let al: Vec<f64> = (0..20).map(|n| ser(n) / ser(0)).collect();
    let tri = |a: usize, b: usize, c: usize| (a + b + c) % 2 == 0 && a <= b + c && b <= a + c && c <= a + b;
    let pairs = |a: usize, b: usize, c: usize, e: usize, j: usize| -> usize {
        fusion(a, b).map(|k| fusion(c, e).filter(|&l| tri(k, l, j)).count()).sum()
    };
    let mut network = 0.0;
    for code in 0..64usize {
        let r: Vec<usize> = (0..6).map(|i| code >> i & 1).collect(); // 12 13 23 14 15 45
        let rim: f64 = r.iter().map(|&n| al[n].powi(2)).product();
        for n2 in fusion(r[0], r[2]) {
            for n3 in fusion(r[1], r[2]) {
                for n4 in fusion(r[3], r[5]) {
                    for n5 in fusion(r[4], r[5]) {
                        for j in 0..=8 {
                            let m = pairs(n2, n3, n4, n5, j) * pairs(r[0], r[1], r[3], r[4], j);
                            network += m as f64 * rim * al[j] * al[n2] * al[n3] * al[n4] * al[n5];
                        }
                    }
                }
            }
        }
    }
    let n = 64;
    let theta: Vec<f64> = (1..=n).map(|k| std::f64::consts::PI * k as f64 / (n + 1) as f64).collect();
    let chi = |j: usize, t: f64| ((j + 1) as f64 * t).sin() / t.sin();
    let wt = |t: f64| 2.0 / (n + 1) as f64 * t.sin() * t.sin();
    let kernel = |r: f64, h: f64| (0..20).map(|j| al[j] * chi(j, r) * chi(j, h)).sum::<f64>();
    let s = |a: usize, c: usize, h: f64| fusion(a, c).map(|j| al[j] * chi(j, h)).sum::<f64>();
    let corner = |r: f64, h: f64| {
        let mut t = 0.0;
        for code in 0..8usize {
            let (a, b, c) = (code & 1, code >> 1 & 1, code >> 2 & 1);
            t += (al[a] * al[b] * al[c]).powi(2) * chi(a, r) * chi(b, r) * s(a, c, h) * s(b, c, h);
        }
        t
    };
    let integral: f64 = theta
        .iter()
        .map(|&r| theta.iter().map(|&h| wt(r) * wt(h) * kernel(r, h) * corner(r, h).powi(2)).sum::<f64>())
        .sum();
    println!("     spin networks {network:.13}   frame formula (10) {integral:.13}");
    check("trace identity to 1e-11", (network - integral).abs() < 1e-11);
}

fn section_charts() {
    println!("H. Stereographic charts on regular and degenerate ancestors");
    let mut seed = 99u64;
    let mut unit = move || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut worst: f64 = 0.0;
    let mut cells = vec![0usize; 12];
    let mut count = 0;
    for kind in 0..12 {
        for _ in 0..20000 {
            let mut x: Vec<[f64; 4]> = (0..3)
                .map(|_| {
                    let v: [f64; 4] = std::array::from_fn(|_| {
                        let (a, b) = (unit(), unit());
                        (-2.0 * (1.0 - a).ln()).sqrt() * (2.0 * std::f64::consts::PI * b).cos()
                    });
                    let r = v.iter().map(|t| t * t).sum::<f64>().sqrt();
                    v.map(|t| t / r)
                })
                .collect();
            let sgn = if unit() < 0.5 { 1.0 } else { -1.0 };
            let central = [sgn, 0.0, 0.0, 0.0];
            let flip = |p: [f64; 4], s: f64| [p[0], s * p[1], s * p[2], s * p[3]];
            match kind {
                1 => x[0] = central,
                2 => x[1] = central,
                3 => x[2] = central,
                4 => { x[0] = central; x[1] = central }
                5 => { x[0] = central; x[1] = central; x[2] = central }
                6 => x[1] = flip(x[0], sgn),
                7 => x[2] = flip(x[1], sgn),
                8 => { x[1] = flip(x[0], sgn); x[2] = flip(x[0], 1.0) }
                9 => { let r = (1.0 - x[0][0] * x[0][0]).sqrt(); x[0] = [0.0, x[0][1] / r, x[0][2] / r, x[0][3] / r] }
                10 => x.iter_mut().for_each(|p| { let r = (1.0 - p[0] * p[0]).sqrt(); *p = [0.0, p[1] / r, p[2] / r, p[3] / r] }),
                11 => { x[0] = central; x[2] = flip(x[1], sgn) }
                _ => {}
            }
            let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
            let v: Vec<[f64; 3]> = x.iter().map(|p| [p[1], p[2], p[3]]).collect();
            let inv = |v: &[[f64; 3]]| [dot(v[0], v[1]), dot(v[0], v[2]), dot(v[1], v[2]), dot(v[0], cross(v[1], v[2]))];
            // Proper frame: e1 along v0, e2 in the half plane of v1, e3 = e1 x e2.
            let any = |e: [f64; 3]| {
                let t = if e[0].abs() < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
                cross(e, t)
            };
            let unitv = |a: [f64; 3]| { let r = dot(a, a).sqrt(); a.map(|t| t / r) };
            let e1 = if dot(v[0], v[0]) > 1e-20 { unitv(v[0]) } else if dot(v[1], v[1]) > 1e-20 { unitv(v[1]) } else { [1.0, 0.0, 0.0] };
            let c = dot(v[1], e1);
            let p = [v[1][0] - c * e1[0], v[1][1] - c * e1[1], v[1][2] - c * e1[2]];
            let e2 = if dot(p, p) > 1e-20 { unitv(p) } else { unitv(any(e1)) };
            let e3 = cross(e1, e2);
            let mut par = Vec::new();
            let mut back = Vec::new();
            let mut scalars = Vec::new();
            for i in 0..3 {
                let s = if x[i][0] >= 0.0 { 1.0 } else { -1.0 };
                let t = [dot(v[i], e1), dot(v[i], e2), dot(v[i], e3)].map(|c| c / (1.0 + s * x[i][0]));
                let t = match i { 0 => [t[0], 0.0, 0.0], 1 => [t[0], t[1], 0.0], _ => t };
                let n = dot(t, t);
                back.push(t.map(|c| 2.0 * c / (1.0 + n)));
                scalars.push(s * (1.0 - n) / (1.0 + n));
                par.push(t);
            }
            let eps = 1e-12;
            assert!(par[0][0] >= -eps && par[0][0] <= 1.0 + eps && par[1][1] >= -eps && par.iter().flatten().all(|c| c.abs() <= 1.0 + eps));
            let (a, b) = (inv(&v), inv(&back));
            (0..4).for_each(|i| worst = worst.max((a[i] - b[i]).abs()));
            (0..3).for_each(|i| worst = worst.max((scalars[i] - x[i][0]).abs()));
            // Ordered simplex of the normalized coordinates in groups 2 and 3.
            let g2 = [(par[1][0] + 1.0) / 2.0, par[1][1]];
            let g3 = par[2].map(|c| (c + 1.0) / 2.0);
            let perm3 = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
            let i3 = perm3.iter().position(|p| g3[p[0]] >= g3[p[1]] && g3[p[1]] >= g3[p[2]]).unwrap();
            cells[(g2[0] < g2[1]) as usize * 6 + i3] += 1;
            count += 1;
        }
    }
    println!("     {count} ancestors in 12 classes; largest invariant error {worst:.2e}; simplex products met {:?}", cells);
    check("chart map reproduces the seven invariants to 1e-12", worst < 1e-12);
}

fn main() {
    let al = alphas(&q(11949, 10000), 24);
    println!("alpha_1..4 = {:?}", (1..5).map(|n| f(&al[n].1)).collect::<Vec<_>>());
    section_constants(&al);
    section_floor(&al);
    section_trace();
    section_charts();
}
