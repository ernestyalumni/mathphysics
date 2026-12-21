//! YM-NA1: can a crossing-free cluster gate replace the corner pairs of YM-R552opt, Theorem B?
//!
//! Standard library only. Build: rustc -O --edition 2021 -C codegen-units=1 ym_na1_clusters.rs
//!
//! For every nonempty set I of block indices in {0,1}^4 (up to the 384 symmetries of the cube) the program decides
//!
//! (A) whether the cluster is crossing-free: every point of the closure of D_I has a neighborhood whose part in D_I lies
//!     in one block V_w, w in I. Blocks are V_i = n i + [0, n+h)^4 with 0 < h < n, so the condition depends only on the
//!     order of the coordinates 0 < n < n+h < 2n+h. If it fails, some set of codimension at least two is met by no
//!     block in its interior relative to D_I, and the pair degeneration of overlapping cubes can occur there;
//!
//! (B) the largest value g_I such that the axis adversary G^ax of YM-R552opt, Section 3 (1 at 0, 1/4 at the axis
//!     neighbors, -1/16 at the diagonal neighbors with three or four nonzero entries, zero rate) satisfies the cluster
//!     gate T_I(G) - (g/|I|) 1 1^T >= 0. For T_I positive definite g_I = |I| / (1^T T_I^{-1} 1). A gate with g <= 1 can
//!     exclude the adversary only if g_I < 1.
//!
//! The values g_I are rational; they are computed in exact arithmetic with i128 fractions.

fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}
#[derive(Clone, Copy, PartialEq, Debug)]
struct F(i128, i128);
impl F {
    fn new(a: i128, b: i128) -> F {
        let g = gcd(a, b).max(1);
        let s = if b < 0 { -1 } else { 1 };
        F(s * a / g, s * b / g)
    }
    fn sub(self, o: F) -> F {
        let g = gcd(self.1, o.1);
        F::new(self.0.checked_mul(o.1 / g).unwrap() - o.0.checked_mul(self.1 / g).unwrap(), (self.1 / g).checked_mul(o.1).unwrap())
    }
    fn mul(self, o: F) -> F {
        let (g, h) = (gcd(self.0, o.1).max(1), gcd(o.0, self.1).max(1));
        F::new((self.0 / g).checked_mul(o.0 / h).unwrap(), (self.1 / h).checked_mul(o.1 / g).unwrap())
    }
    fn inv(self) -> F {
        F::new(self.1, self.0)
    }
    fn value(self) -> f64 {
        self.0 as f64 / self.1 as f64
    }
}

fn adversary(a: usize, b: usize) -> F {
    match (a ^ b).count_ones() {
        0 => F(1, 1),
        1 => F(1, 4),
        2 => F(0, 1),
        _ => F(-1, 16),
    }
}

/// (g_I, smallest pivot positive?) by exact elimination of T x = 1.
fn gate(blocks: &[usize]) -> Option<F> {
    let k = blocks.len();
    let mut m: Vec<Vec<F>> = (0..k).map(|r| (0..k).map(|c| adversary(blocks[r], blocks[c])).chain([F(1, 1)]).collect()).collect();
    for p in 0..k {
        if m[p][p].0 <= 0 {
            return None; // T_I is not positive definite
        }
        for r in p + 1..k {
            let q = m[r][p].mul(m[p][p].inv());
            for c in p..=k {
                m[r][c] = m[r][c].sub(q.mul(m[p][c]));
            }
        }
    }
    // 1^T T^{-1} 1 = sum over pivots of (reduced right side)^2 / pivot
    let mut s = F(0, 1);
    for p in 0..k {
        let t = m[p][k].mul(m[p][k]).mul(m[p][p].inv());
        s = s.sub(F(-t.0, t.1));
    }
    Some(F(k as i128, 1).mul(s.inv()))
}

/// Elementary intervals of one coordinate: [0,n), [n,n+h), [n+h,2n+h); a block with index 0 covers the first two, a
/// block with index 1 the last two. A point is given per coordinate by the set of intervals that touch it.
fn crossing_free(blocks: &[usize]) -> bool {
    let touch: [&[usize]; 7] = [&[0], &[0], &[0, 1], &[1], &[1, 2], &[2], &[2]];
    let covers = |w: usize, m: usize, interval: usize| if w >> m & 1 == 0 { interval < 2 } else { interval > 0 };
    for code in 0..7usize.pow(4) {
        let t: Vec<&[usize]> = (0..4).map(|m| touch[code / 7usize.pow(m as u32) % 7]).collect();
        let mut cells: Vec<u32> = Vec::new(); // for each local cell in D_I, the mask of blocks that contain it
        let total: usize = t.iter().map(|x| x.len()).product();
        for c in 0..total {
            let mut r = c;
            let mut mask = 0u32;
            let mut pick = [0; 4];
            for m in 0..4 {
                pick[m] = t[m][r % t[m].len()];
                r /= t[m].len();
            }
            for (k, &w) in blocks.iter().enumerate() {
                if (0..4).all(|m| covers(w, m, pick[m])) {
                    mask |= 1 << k;
                }
            }
            if mask != 0 {
                cells.push(mask);
            }
        }
        if !cells.is_empty() && cells.iter().fold(u32::MAX, |a, b| a & b) == 0 {
            return false;
        }
    }
    true
}

fn main() {
    // checks: the pair gates are 15/16 for three or four coordinates, 5/4 for an axis pair, and the full cube is 27/16
    assert_eq!(gate(&[0, 7]), Some(F(15, 16)));
    assert_eq!(gate(&[0, 15]), Some(F(15, 16)));
    assert_eq!(gate(&[0, 1]), Some(F(5, 4)));
    let all: Vec<usize> = (0..16).collect();
    assert_eq!(gate(&all), Some(F(27, 16)));
    assert!(crossing_free(&[0]) && crossing_free(&all) && !crossing_free(&[0, 7]) && !crossing_free(&[0, 3]));
    // orbit representatives under coordinate permutations and reflections
    let mut perms = Vec::new();
    for a in 0..4 { for b in 0..4 { for c in 0..4 { for d in 0..4 {
        if a != b && a != c && a != d && b != c && b != d && c != d { perms.push([a, b, c, d]); }
    } } } }
    let mut maps: Vec<Vec<usize>> = Vec::new();
    for p in &perms {
        for flip in 0..16 {
            maps.push((0..16).map(|v| (0..4).map(|m| (v >> p[m] & 1) << m).sum::<usize>() ^ flip).collect());
        }
    }
    let mut seen = vec![false; 1 << 16];
    let (mut classes, mut free, mut low_free, mut low_cross) = (0, 0, 0, 0);
    let (mut min_free, mut min_cross) = ((f64::INFINITY, 0usize), (f64::INFINITY, 0usize));
    let mut singular = 0;
    for set in 1usize..1 << 16 {
        if seen[set] {
            continue;
        }
        for m in &maps {
            seen[(0..16).filter(|&v| set >> v & 1 == 1).map(|v| 1 << m[v]).sum::<usize>()] = true;
        }
        classes += 1;
        let blocks: Vec<usize> = (0..16).filter(|&v| set >> v & 1 == 1).collect();
        let ok = crossing_free(&blocks);
        let Some(g) = gate(&blocks) else {
            singular += 1;
            println!("not positive definite: {blocks:?}");
            continue;
        };
        if ok {
            free += 1;
            low_free += (g.value() < 1.0) as usize;
            if g.value() < min_free.0 { min_free = (g.value(), set); }
            println!("crossing-free {blocks:?}: g_I = {}/{} = {:.6}", g.0, g.1, g.value());
        } else {
            low_cross += (g.value() < 1.0) as usize;
            if g.value() < min_cross.0 { min_cross = (g.value(), set); }
        }
    }
    let show = |set: usize| (0..16).filter(|&v| set >> v & 1 == 1).collect::<Vec<_>>();
    println!("classes {classes}, crossing-free {free}, singular {singular}");
    println!("crossing-free clusters with g_I < 1: {low_free}; smallest g_I {:.6} at {:?}", min_free.0, show(min_free.1));
    println!("clusters with a crossing and g_I < 1: {low_cross}; smallest g_I {:.6} at {:?}", min_cross.0, show(min_cross.1));
}
