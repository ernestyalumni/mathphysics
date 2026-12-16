//! YM-R550r: exact control of the R550 zero-coupling plaquette stencil (Claude Opus 5.5).
//!
//! Chart, from the R511 design: fine periodic torus of even side L in four directions, time is
//! axis 0, cells are 2^4 blocks with an even root. The forest parent of a nonroot site removes its
//! lowest set parity bit. Forest links are rooted to the identity. The straight coarse product
//! from root a in direction mu is U(a,mu) U(a+e_mu,mu); its first half is a forest link and its
//! second half, the link at the site with parity exactly e_mu in direction mu, is prescribed (W).
//! All other links are free.
//!
//! Stencil, from R550 at e066e4dd: the spatial (2,3) plaquette with base parity (0,1,0,0).
//!
//! Predictions committed before the first run:
//!  P1. L = 4: 240 forest, 64 prescribed, 720 free links (the R511 counts); for L = 6 and 8 the
//!      counts are 15, 4 and 64 - 19 = 45 per cell.
//!  P2. For every base of parity (0,1,0,0) the four stencil links are distinct and free, and no
//!      coarse record (forest or prescribed) contains them, for L = 4, 6, 8.
//!  P3. At beta zero, exact averages over the binary tetrahedral group 2T (a spherical 5-design,
//!      verified here through degree 5) give E[tau(U_P)] = 0 and E[tau(U_P)^2] = 1/4.
//!  P4. Two-copy estimator of E|E[f | W_S]|^2: correct design 0; copies coupled through a shared
//!      inner draw 1/4 (detected); all four stencil links wrongly held fixed 1/4 (detected);
//!      exactly one stencil link wrongly held fixed 0 (NOT detected by this plaquette mark).
//!  P5. A single rooted-link mark tau(U'_e) detects the one-link mutation: 1/4 instead of 0.

type Q = [f64; 4];
fn qmul(a: Q, b: Q) -> Q {
    [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
     a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
     a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
     a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]]
}
fn qinv(a: Q) -> Q { [a[0], -a[1], -a[2], -a[3]] }
fn tau(a: Q) -> f64 { a[0] } // Re tr U / 2 for U in SU(2)

fn binary_tetrahedral() -> Vec<Q> {
    let mut g = Vec::new();
    for i in 0..4 { for s in [1.0, -1.0] { let mut q = [0.0; 4]; q[i] = s; g.push(q); } }
    for m in 0..16u32 { g.push([0, 1, 2, 3].map(|k| if (m >> k) & 1 == 1 { -0.5 } else { 0.5 })); }
    g
}

/// Sphere moments E[prod a_i^{alpha_i}] on S^3 versus the 2T average, for all |alpha| <= 5.
fn design_check(g: &[Q]) -> (usize, f64) {
    let dfact = |k: u32| -> f64 { (1..=k).filter(|j| j % 2 == 1).map(|j| j as f64).product() };
    let (mut n, mut worst) = (0usize, 0.0f64);
    for a0 in 0..=5u32 { for a1 in 0..=5 - a0 { for a2 in 0..=5 - a0 - a1 { for a3 in 0..=5 - a0 - a1 - a2 {
        let al = [a0, a1, a2, a3];
        let avg: f64 = g.iter().map(|q| (0..4).map(|i| q[i].powi(al[i] as i32)).product::<f64>()).sum::<f64>() / g.len() as f64;
        let exact = if al.iter().any(|x| x % 2 == 1) { 0.0 } else {
            let k: u32 = al.iter().sum::<u32>() / 2;
            let num: f64 = al.iter().map(|&x| dfact(x.saturating_sub(1))).product();
            let den: f64 = (0..k).map(|j| 4.0 + 2.0 * j as f64).product();
            num / den
        };
        n += 1; worst = worst.max((avg - exact).abs());
    } } } }
    (n, worst)
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Kind { Forest, Prescribed, Free }

fn classify(l: usize) -> (Vec<Kind>, impl Fn([usize; 4]) -> usize, impl Fn(usize, usize) -> usize) {
    let n = l * l * l * l;
    let site = move |c: [usize; 4]| c[0] + l * (c[1] + l * (c[2] + l * c[3]));
    let coords = move |mut v: usize| -> [usize; 4] { let mut c = [0; 4]; for k in 0..4 { c[k] = v % l; v /= l; } c };
    let link = move |v: usize, mu: usize| 4 * v + mu;
    let mut kind = vec![Kind::Free; 4 * n];
    for v in 0..n {
        let c = coords(v);
        let par: Vec<usize> = (0..4).filter(|&k| c[k] % 2 == 1).collect();
        if let Some(&low) = par.first() {
            // forest link from the parent (lowest set parity bit removed) to v, in direction `low`
            let mut p = c; p[low] -= 1;
            kind[link(site(p), low)] = Kind::Forest;
            if par.len() == 1 { kind[link(v, low)] = Kind::Prescribed; } // second half of the straight coarse product
        }
    }
    (kind, site, link)
}

fn main() {
    println!("YM-R550r zero-coupling stencil control (Claude Opus 5.5; R550 at e066e4dd, R511 chart)");
    for l in [4usize, 6, 8] {
        let (kind, site, link) = classify(l);
        let cells = (l / 2).pow(4);
        let count = |k: Kind| kind.iter().filter(|&&x| x == k).count();
        let (f, p, fr) = (count(Kind::Forest), count(Kind::Prescribed), count(Kind::Free));
        let p1 = f == 15 * cells && p == 4 * cells && fr == 45 * cells;
        // stencil bases: parity exactly (0,1,0,0)
        let (mut bases, mut ok) = (0usize, 0usize);
        for x0 in (0..l).step_by(2) { for x1 in (1..l).step_by(2) { for x2 in (0..l).step_by(2) { for x3 in (0..l).step_by(2) {
            let b = [x0, x1, x2, x3];
            let sh = |c: [usize; 4], mu: usize| { let mut d = c; d[mu] = (d[mu] + 1) % l; d };
            let links = [link(site(b), 2), link(site(sh(b, 2)), 3), link(site(sh(b, 3)), 2), link(site(b), 3)];
            let mut sorted = links; sorted.sort(); let distinct = sorted.windows(2).all(|w| w[0] != w[1]);
            bases += 1;
            if distinct && links.iter().all(|&e| kind[e] == Kind::Free) { ok += 1; }
        } } } }
        println!("L={l}: forest {f}, prescribed {p}, free {fr} (cells {cells}; P1 {}); stencil bases {bases}, all four links distinct and free at {ok} (P2 {})",
            if p1 { "holds" } else { "FAILS" }, if ok == bases { "holds" } else { "FAILS" });
    }
    // negative geometry control: the even-root (1,2) plaquette that R511 marks has three forest links
    let (kind, site, link) = classify(4);
    let a = [0usize, 0, 0, 0];
    let sh = |c: [usize; 4], mu: usize| { let mut d = c; d[mu] = (d[mu] + 1) % 4; d };
    let r511 = [link(site(a), 1), link(site(sh(a, 1)), 2), link(site(sh(a, 2)), 1), link(site(a), 2)];
    println!("control: R511's even-root (1,2) plaquette link kinds {:?} (R511 states three forest links and one free)", r511.map(|e| kind[e]));

    let g = binary_tetrahedral();
    let (nm, worst) = design_check(&g);
    println!("2T has {} elements; {nm} monomials of degree <= 5 match the S^3 moments to {worst:.1e}", g.len());
    let (mut s1, mut s2, mut cnt) = (0.0f64, 0.0f64, 0usize);
    for &q1 in &g { for &q2 in &g { for &q3 in &g { for &q4 in &g {
        let u = qmul(qmul(q1, q2), qmul(qinv(q3), qinv(q4)));
        s1 += tau(u); s2 += tau(u) * tau(u); cnt += 1;
    } } } }
    let (m1, m2) = (s1 / cnt as f64, s2 / cnt as f64);
    println!("P3: E[tau(U_P)] = {m1}, E[tau(U_P)^2] = {m2} (exact over 2T^4, {cnt} words; P3 {})", if m1 == 0.0 && m2 == 0.25 { "holds" } else { "FAILS" });
    // P4: two-copy products
    let correct = m1 * m1;
    let coupled = m2;
    let all_fixed = m2;
    let mut one_fixed = 0.0f64;
    for &v in &g {
        let mut e = 0.0; let mut c = 0usize;
        for &q2 in &g { for &q3 in &g { for &q4 in &g { e += tau(qmul(qmul(v, q2), qmul(qinv(q3), qinv(q4)))); c += 1; } } }
        let e = e / c as f64;
        one_fixed += e * e / g.len() as f64;
    }
    println!("P4: two-copy E[f1 f2]: correct {correct}; coupled copies {coupled}; all four links fixed {all_fixed}; one link fixed {one_fixed} (P4 {})",
        if correct == 0.0 && coupled == 0.25 && all_fixed == 0.25 && one_fixed == 0.0 { "holds: the one-link mutation is invisible to this mark" } else { "FAILS" });
    let single_correct: f64 = { let m: f64 = g.iter().map(|&q| tau(q)).sum::<f64>() / g.len() as f64; m * m };
    let single_fixed: f64 = g.iter().map(|&q| tau(q) * tau(q)).sum::<f64>() / g.len() as f64;
    println!("P5: single rooted-link mark: correct {single_correct}, link wrongly fixed {single_fixed} (P5 {})", if single_correct == 0.0 && single_fixed == 0.25 { "holds" } else { "FAILS" });
}
