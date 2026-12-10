// Index coverage for the stronger induction. Store width exponents, in units
// of t. A cell is entered only after its two required parents have been found.
use std::collections::BTreeSet;
fn factor_log2(c: u32, k: u32) -> f64 {
    if c <= k + 1 {
        0.0
    } else {
        (2f64.powi((c - k) as i32) - 1.0).log2()
    }
}
fn start_log2(k: u32, a: u32, b: u32) -> f64 {
    factor_log2(a, k) + factor_log2(b, k) - 2f64.powi(k as i32) - 40f64.log2()
}
fn transverse_check(k: u32, plane: u32, width: u32, opposite: u32) {
    // Move the tested width to the first slot. One spectator equals the short side.
    let initial = start_log2(plane, plane, opposite);
    let contractions = width - plane;
    assert!(initial <= -(9f64).log2());
    let alpha = (29.0f64 / 50.0).log2();
    let final_log = -alpha + 2f64.powi(contractions as i32) * (initial + alpha);
    let target = -2.0 * (3f64.log2() + 4f64.powi(k as i32) * 100f64.log2());
    assert!(final_log <= target);
}
fn main() {
    let mut covered = BTreeSet::new();
    for a in 1..=6 {
        for b in 1..=6 {
            covered.insert((a, b));
        }
    }
    let mut plane_cells = 0usize;
    let mut widths_added = 0usize;
    for k in 0..=32 {
        let n = k + 3;
        let w = 2 * k + 5;
        let old = w + 1;
        let new = w + 3;
        let mut next = BTreeSet::new();
        for a in 1..=old {
            for b in 1..=old {
                assert!(covered.contains(&(a, b)));
                assert!(start_log2(n, a, b) <= -200f64.log2());
                next.insert((a, b));
                plane_cells += 1;
            }
        }
        for b in 1..=old {
            assert!(next.contains(&(w, b)) && next.contains(&(w + 1, b)));
            transverse_check(k, n + 1, w, b);
            for a in old + 1..=new {
                assert!(next.insert((a, b)));
                widths_added += 1;
            }
        }
        for a in 1..=new {
            assert!(next.contains(&(a, w)) && next.contains(&(a, w + 1)));
            transverse_check(k, n + 1, w, a);
            for b in old + 1..=new {
                assert!(next.insert((a, b)));
                widths_added += 1;
            }
        }
        for b in 1..=old {
            transverse_check(k, n, w, b);
        } // C4 on the full interval
        assert_eq!(next.len(), (new * new) as usize);
        assert!(next.contains(&(n + 2, n + 2))); // four equal loop sides at k+1
        covered = next;
    }
    println!("k=0..32, theta=1/2: {plane_cells} plane inputs, {widths_added} new width pairs, complete coverage; C1-C4 pass.");
}
