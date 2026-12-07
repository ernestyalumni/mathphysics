// Exact two-slice transfer traces, using the registered Wilson cycle coordinates.
#[allow(dead_code)]
mod transfer {
    include!("../YM-R87/spectra.rs");

    fn transform(a: &mut [BigInt]) {
        let mut h = 1;
        while h < a.len() {
            for chunk in a.chunks_exact_mut(2*h) {
                let (lo, hi) = chunk.split_at_mut(h);
                for (x, y) in lo.iter_mut().zip(hi) {
                    let minus = &*x - &*y;
                    *x += &*y;
                    *y = minus;
                }
            }
            h *= 2;
        }
    }

    fn second(g: &Geometry, neutral: &Sector, s: u32) -> Nat {
        let mut a: Vec<BigInt> = g.length.iter()
            .map(|&l| BigInt::from(n(s-1).pow(l) * n(s+1).pow(g.edges-l)))
            .collect();
        transform(&mut a);
        for x in &mut a { *x = &*x * &*x; }
        transform(&mut a);
        let q = BigInt::from(a.len());
        let mut delta = vec![n(0); neutral.labels.len()];
        delta[0] = n(1);
        let mag = neutral.magnetic(delta);
        let mut total = n(0);
        for (weight, z) in mag.iter().zip(&neutral.labels) {
            let autocorr = &a[*z] / &q;
            assert_eq!(&autocorr * &q, a[*z]);
            total += weight * weight * autocorr.to_biguint().unwrap();
        }
        total
    }

    fn moment_upper(trace: &Nat, ground: &Ratio, power: u32) -> Ratio {
        let bot = ground.top.pow(power);
        let top = trace * ground.bot.pow(power) - &bot;
        Ratio { top, bot }
    }

    pub(super) fn run() {
        for s in [2,3,4,5,8] {
            let mut moments = Vec::new();
            for lx in [1,2] {
                let g = Geometry::new(lx,2,2);
                let neutral = Sector::new(&g,0,s);
                let (ground, ground_high) = neutral.bounds();
                let z1 = full_trace(&g,&neutral,s);
                let z2 = second(&g,&neutral,s);
                println!("s={s} lx={lx} z1={z1} z2={z2} u1_upper_x1e12={} u2_upper_x1e12={}",
                    moment_upper(&z1,&ground,1).upper_digits(),
                    moment_upper(&z2,&ground,2).upper_digits());
                for tag in (1..8).filter(|x| lx == 1 || [1,3,7].contains(x)) {
                    let (low,high) = Sector::new(&g,tag,s).bounds();
                    println!("s={s} lx={lx} sector={tag} lower_x1e12={} upper_x1e12={}",
                        low.div(&ground_high).lower_digits(), high.div(&ground).upper_digits());
                }
                moments.push((z1,z2));
            }
            let (b1,b2) = &moments[0];
            let (c1,c2) = &moments[1];
            let lhs = c1.pow(2) * b2.pow(2);
            let rhs = c2 * b1.pow(4);
            println!("s={s} D1_sign={:?}", lhs.cmp(&rhs));
        }
    }
}
fn main() { transfer::run(); }
