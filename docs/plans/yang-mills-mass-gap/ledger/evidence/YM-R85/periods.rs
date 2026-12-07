use num_bigint::BigUint;
use std::cmp::Ordering;

// Spins label a cyclic slice. A row transfer counts every horizontal edge
// on the first slice and every bond to the following slice, once.
fn spin_trace(width: u32, height: u32, s: u32) -> BigUint {
    let dim = 1_usize << width;
    let mask = dim - 1;
    let mut matrix = vec![vec![BigUint::from(0_u32); dim]; dim];
    for (i, row) in matrix.iter_mut().enumerate() {
        let shifted = ((i << 1) & mask) | (i >> (width - 1));
        let horizontal = width - (i ^ shifted).count_ones();
        for (j, entry) in row.iter_mut().enumerate() {
            let vertical = width - (i ^ j).count_ones();
            *entry = BigUint::from(s).pow(horizontal + vertical);
        }
    }
    let mut trace = BigUint::from(0_u32);
    for start in 0..dim {
        let mut paths = matrix[start].clone();
        for _ in 1..height {
            let mut next = vec![BigUint::from(0_u32); dim];
            for (row, count) in matrix.iter().zip(paths) {
                for (target, weight) in next.iter_mut().zip(row) {
                    *target += &count * weight;
                }
            }
            paths = next;
        }
        trace += &paths[start];
    }
    trace
}

fn partition(a: u32, b: u32, s: u32) -> BigUint {
    let area = a * b;
    let gauge = BigUint::from(s + 1).pow(area) + BigUint::from(s - 1).pow(area);
    let spin = spin_trace(a.min(b), a.max(b), s);
    gauge * spin.pow(2)
}

fn main() {
    println!("a b s sign");
    for (a, b) in [(1, 1), (1, 2), (2, 1), (2, 2), (4, 1), (8, 1), (16, 1)] {
        for s in [2, 3, 4, 5, 8] {
            let z = partition(a, b, s);
            let zt = partition(2 * a, b, s);
            let zs = partition(a, 2 * b, s);
            let zts = partition(2 * a, 2 * b, s);
            let left = (&zt * &zs).pow(2);
            let right = &zts * z.pow(4);
            let sign = match left.cmp(&right) {
                Ordering::Less => "-",
                Ordering::Equal => "0",
                Ordering::Greater => "+",
            };
            println!("{a} {b} {s} {sign}");
            if (a == b || (b == 1 && a == 4)) && s == 2 {
                println!("  Z stripped (base, time, space, both): {z} {zt} {zs} {zts}");
            }
        }
    }
}
