// Count sign disagreements on the six plaquettes of a one-site Q8 torus.
// Modulo its center, Q8 is F2^2. Its commutator is the alternating pairing.
// Each quotient 4-tuple lifts in exactly 2^4 ways.
fn main() {
    for twist in 0..8 {
        let mut counts = [0_u32; 7];
        for code in 0..256 {
            let holonomy = [code & 3, (code >> 2) & 3, (code >> 4) & 3, code >> 6];
            let mut mismatches = 0;
            for mu in 0..4 {
                for nu in mu + 1..4 {
                    let a = holonomy[mu];
                    let b = holonomy[nu];
                    let pairing = ((a & 1) * (b >> 1)) ^ ((a >> 1) * (b & 1));
                    let target = if mu == 0 { (twist >> (nu - 1)) & 1 } else { 0 };
                    mismatches += usize::from(pairing != target);
                }
            }
            counts[mismatches] += 16;
        }
        assert_eq!(counts.iter().sum::<u32>(), 4096);
        println!("{twist:03b} {counts:?}");
    }
}
