// Independent direct sum over all (X_0,...,X_2,Y_0,...,Y_{t-1}).
// The two uniform single-site reference measures contribute a common factor.
fn half(x: usize) -> i128 {
    let first = x >> 1;
    let second = x & 1;
    (1_i128 << (first + second)) * if first == second { 3 } else { 1 }
}

fn step(x: usize, y: usize) -> i128 {
    let g0 = [[1, 2], [2, 5]];
    let g1 = [[3, 1], [1, 3]];
    half(x) * half(y) * g0[x >> 1][y >> 1] * g1[x & 1][y & 1]
}

fn sums(time: usize) -> [i128; 3] {
    let variables = 3 + time;
    let mut totals = [0; 3];
    let mut path = vec![0; variables];
    for mut assignment in 0..4_usize.pow(variables as u32) {
        for x in &mut path {
            *x = assignment % 4;
            assignment /= 4;
        }
        let open = &path[..3];
        let loop_path = &path[3..];
        let body: i128 = open.windows(2).chain(loop_path.windows(2))
            .map(|pair| step(pair[0], pair[1])).product();
        let old = loop_path[time - 1];
        let new = open[2];
        let intermediate = (new & 2) | (old & 1);
        for (stage, from) in [old, intermediate, new].into_iter().enumerate() {
            totals[stage] += body * step(from, loop_path[0]);
        }
    }
    totals
}

fn main() {
    let short = sums(2);
    let long = sums(4);
    for row in [short, long] {
        println!("{row:?}");
        assert!(91 * row[2] > 90 * row[0]);
    }
    // Short first-stage ratio exceeds its long counterpart, reversing its cost difference.
    assert!(short[1] * long[0] > long[1] * short[0]);
    // The full ratio still improves with increasing time.
    assert!(short[2] * long[0] < long[2] * short[0]);
}
