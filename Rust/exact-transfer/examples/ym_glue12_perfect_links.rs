// Exhaustive check of a period-2 set S of links of Z^4 with one S-link in every plaquette,
// and of its four translates as a coloring of all links.
fn main() {
    let sets: [[&str; 4]; 4] = [
        ["0000", "1000", "0111", "1111"],
        ["0010", "0110", "1001", "1101"],
        ["0001", "0011", "1100", "1110"],
        ["0100", "0101", "1010", "1011"],
    ];
    let idx = |s: &str| -> usize { s.bytes().enumerate().map(|(i, b)| ((b - b'0') as usize) << i).sum() };
    let mut d = [9usize; 16];
    for (mu, a) in sets.iter().enumerate() {
        for s in a { let p = idx(s); assert_eq!(d[p], 9); d[p] = mu; }
    }
    assert!(d.iter().all(|&x| x < 4));
    let in_s = |p: usize, mu: usize, t: usize| d[p ^ t] == mu;
    let ts = ["0000", "1100", "1010", "0110"].map(|s| idx(s));
    let mut bad = 0;
    for &t in &ts { for p in 0..16 { for m in 0..4 { for n in (m + 1)..4 {
        let c = [(p, m), (p, n), (p ^ (1 << n), m), (p ^ (1 << m), n)].iter().filter(|&&(q, r)| in_s(q, r, t)).count();
        if c != 1 { bad += 1; }
    }}}}
    println!("plaquettes with a count other than one: {bad} of {}", 4 * 16 * 6);
    let mut badc = 0;
    for p in 0..16 { for m in 0..4 { if ts.iter().filter(|&&t| in_s(p, m, t)).count() != 1 { badc += 1; } } }
    println!("links not covered exactly once by the four translates: {badc} of 64");
    let lines = (0..16).all(|p| d[p ^ (1 << d[p])] == d[p]);
    println!("direction constant along each line: {lines}");
}
