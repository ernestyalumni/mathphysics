// Second implementation of the constants and of the link counts of YM-GLUE2, Theorems 1-3.
// Written from the statement of Lemma 2 alone.   rustc -O recount.rs && ./recount
use std::collections::BTreeSet;

type Link = ([i32; 4], usize);
type Face = [Link; 4];
const BETA: f64 = 2.3898;

fn shift(s: [i32; 4], d: usize, by: i32) -> [i32; 4] {
    let mut t = s;
    t[d] += by;
    t
}

fn face(s: [i32; 4], a: usize, b: usize) -> Face {
    let (a, b) = (a.min(b), a.max(b));
    [(s, a), (shift(s, a, 1), b), (shift(s, b, 1), a), (s, b)]
}

/// All faces containing a link, in `dimension` directions.
fn faces_at(l: Link, dimension: usize) -> Vec<Face> {
    (0..dimension).filter(|&d| d != l.1).flat_map(|d| [face(l.0, l.1, d), face(shift(l.0, d, -1), l.1, d)]).collect()
}

fn link_between(a: [i32; 4], b: [i32; 4]) -> Link {
    let d = (0..4).find(|&d| a[d] != b[d]).unwrap();
    (if a[d] < b[d] { a } else { b }, d)
}

/// Three faces at the origin spanned by the signed directions.
fn corner(signs: [i32; 3]) -> BTreeSet<Link> {
    let o = [0; 4];
    let e = |i: usize| shift(o, i, signs[i]);
    let mut out = BTreeSet::new();
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        let far = shift(e(i), j, signs[j]);
        for (a, b) in [(o, e(i)), (o, e(j)), (e(i), far), (e(j), far)] {
            out.insert(link_between(a, b));
        }
    }
    out
}

fn cube(n: i32, dimension: usize) -> BTreeSet<Link> {
    let mut out = BTreeSet::new();
    for code in 0..n.pow(dimension as u32) {
        let mut s = [0; 4];
        let mut c = code;
        for x in s.iter_mut().take(dimension) {
            *x = c % n;
            c /= n;
        }
        for d in 0..dimension {
            if s[d] + 1 < n {
                out.insert((s, d));
            }
        }
    }
    out
}

/// Ratio int sinh(l b w) sinh(a b t) / int sinh(l b w) cosh(a b t), with t = sin x.
fn sigma(a: f64, l: f64) -> f64 {
    let n = 4000;
    let h = std::f64::consts::FRAC_PI_2 / n as f64;
    let (mut p, mut q) = (0.0, 0.0);
    for i in 0..=n {
        let (t, w) = (i as f64 * h).sin_cos();
        let c = if i == 0 || i == n { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 };
        let f = c * w * if l == 0.0 { w } else { (l * BETA * w).sinh() };
        p += f * (a * BETA * t).sinh();
        q += f * (a * BETA * t).cosh();
    }
    p / q
}

fn count(name: &str, block: &BTreeSet<Link>, dimension: usize, extra: usize, rho: &[f64]) {
    let touching: BTreeSet<Face> = block.iter().flat_map(|&l| faces_at(l, dimension)).collect();
    let outside = |f: &Face| f.iter().filter(|l| !block.contains(l)).count();
    let exterior: BTreeSet<Face> = touching.iter().filter(|f| outside(f) > 0).cloned().collect();
    let private = |f: &Face| f.iter().any(|l| !block.contains(l) && touching.iter().filter(|g| g.contains(l)).count() == 1);
    let links: BTreeSet<Link> = exterior.iter().flatten().filter(|l| !block.contains(l)).cloned().collect();
    let (mut good, mut sum) = (0, 0.0);
    for k in &links {
        let at: Vec<&Face> = exterior.iter().filter(|f| f.contains(k)).collect();
        let mut best: Option<usize> = None;
        for p in &at {
            if at.iter().any(|f| f != p && !private(f)) {
                continue;
            }
            for i in p.iter().filter(|l| block.contains(l)) {
                let others: Vec<Face> = faces_at(*i, dimension).into_iter().filter(|f| f != *p).collect();
                let free = others.iter().filter(|f| f.iter().filter(|l| block.contains(l)).count() == 1 && private(f)).count();
                let l = others.len() - free + usize::from(free == 1) + extra;
                best = Some(best.map_or(l, |b| b.min(l)));
            }
        }
        if let Some(l) = best {
            good += 1;
            sum += rho[l];
        }
    }
    println!("{name:22} d={dimension} links {:3} exterior faces {:3} good {good:3} of {:3} sum/links {:.4}", block.len(), exterior.len(), links.len(), sum / block.len() as f64);
}

fn main() {
    let rho: Vec<f64> = (0..12).map(|l| sigma(1.0, l as f64)).collect();
    println!("rho_0..5 {:?}", &rho[..6].iter().map(|v| format!("{v:.6}")).collect::<Vec<_>>());
    println!("sigma(2,2) {:.6}  three times {:.6}  2 rho_1 {:.6}  1/sqrt2 {:.6}", sigma(2.0, 2.0), 3.0 * sigma(2.0, 2.0), 2.0 * rho[1], 0.5f64.sqrt());
    let mut two = corner([1, 1, 1]);
    two.extend(corner([1, -1, -1]));
    let single: BTreeSet<Link> = [([0; 4], 0)].into_iter().collect();
    for (name, block) in [("single link", single), ("corner", corner([1, 1, 1])), ("two-corner", two), ("slice cube 3", cube(3, 3)), ("slice cube 4", cube(4, 3))] {
        count(name, &block, 3, 2, &rho);
        count(name, &block, 4, 0, &rho);
    }
    count("4-cube 4", &cube(4, 4), 4, 0, &rho);
    count("4-cube 5", &cube(5, 4), 4, 0, &rho);
}
