// YM-R110xp. The numbers used in the small-torus theorem (YM-R110x), recomputed.  Only std is used.
// Floating point on fine grids: a check of the arithmetic, not an interval proof.
use std::f64::consts::PI;
fn main() {
    // Lemma 2: x1 = 1-d, d <= 1-e^{-p} < 1/2, (1-d)^2+d^2 >= e^{-p}  =>  d <= (1-sqrt(2e^{-p}-1))/2
    let (mut a, mut b, mut c, mut e) = (0f64, 0f64, 0f64, 0f64);
    for i in 1..=100000 { let p = i as f64/100000.0/9.0;
        let d = 0.5*(1.0-(2.0*(-p).exp()-1.0).sqrt()); let y = d*d*p.exp();
        a = a.max(d/p); b = b.max(d/(1.0-d)/p); c = c.max(y/(p*p)); e = e.max(-2.0*(1.0-y).ln()/(p*p)); }
    println!("Lemma 2, sup over 0<p<=1/9: d/p {:.4} (text .502), s/p {:.4} (.54), (1-y1)/p^2 {:.4} (.282), p(2t)/p^2 {:.4} (.58)", a, b, c, e);
    let k: f64 = 1.0/19.0;
    println!("Prop 3: (2k+.58k^2)/k {:.5} (2.031), 2.031k {:.4} < 1/9 = {:.4}, .58*2.031^2 {:.4} (12/5)", 2.0+0.58*k, 2.031*k, 1.0/9.0, 0.58*2.031f64.powi(2));
    println!("        circles: (2k+2(.54k)^2)/k {:.5} (2.031), .54*2.031*5/12 {:.4} (<= 1); -log(2.4*.007)/3 = {:.4} (1.3)", 2.0+2.0*0.54*0.54*k, 0.54*2.031*5.0/12.0, -(2.4f64*0.007).ln()/3.0);
    // Lemma 7 with eps1 = 1/5
    let q: f64 = 0.2; let m = q*q/2.0; let n = 4.0*q*q+q*q/(1.0-m).powi(2);
    println!("Lemma 7: new price {:.4} = {:.4} eps1^2 (5.05, .21); decrease per unit of m at m = {:.2}: {:.4} > 0", n, n/(q*q), m, 2.0*(1.0-m)*(1.0-n)-m*q*q/2.0);
    println!("slope: 36*11/(3 pi^2) = {:.4}, minus 1/16 = {:.4} (13)", 132.0/(PI*PI), 132.0/(PI*PI)-0.0625);
    // Lemma 9, eta in (0,1/2].  |w3 x w4| = |w3||w4| cos(phi) >= s with s^2 = 1-eta^2/4, w4 = |w4|(cos(phi) e2 + sin(phi) e1).
    // |w x e1| <= (eta/2)/|w3|;  w x e2 = (w x w4)/(|w4| cos(phi)) - tan(phi) (w x e1);  tan(phi) <= (eta/2)/s.
    let mut w = [0f64; 6];
    for i in 1..=50000 { let h = i as f64/100000.0; let s = (1.0-h*h/4.0).sqrt();
        let d3 = (2.0-2.0*s).sqrt(); let x1 = h/2.0/s; let x2 = h/2.0/s + x1*x1; let r = (x1*x1+x2*x2).sqrt();
        let v = (2.0-2.0*(1.0-r*r).sqrt()).sqrt();
        for (k, y) in [d3/h, x1/h, x2/h, r/h, v/h, r*r].iter().enumerate() { w[k] = w[k].max(*y); } }
    println!("Lemma 9, sup over eta<=1/2: |O3-e1|/eta {:.4} (.51), |w x e1|/eta {:.4} (.52), |w x e2|/eta {:.4} (.67), |w|/eta {:.4} (.85), |O-s|/eta {:.4} (.88), |w1||w2| {:.3} (.19 < .96)", w[0], w[1], w[2], w[3], w[4], w[5]);
    println!("         2*(2.13+.88)^2 = {:.2} (19)", 2.0*(2.13f64+0.88).powi(2));
    // Lemma 11: the limit, and formula (6) for M = 1 summed directly
    let mut kinf = 0.0; for a in -60i32..=60 { for b in -30i32..=30 { for c in -30i32..=30 { if b%2 != 0 || c%2 != 0 {
        let x = PI*((a as f64/3.0).powi(2)+(b*b+c*c) as f64).sqrt(); let t = (-3.0*x).exp(); kinf += 2.0*((1.0+t)/(1.0-t)).ln(); } } } }
    println!("Lemma 11: kappa_inf = {:.7} (.0033628); -log(2 exp(-kappa_inf)-1) = {:.6} (.0067..)", kinf, -(2.0*(-kinf as f64).exp()-1.0).ln());
    for l in [4usize, 8, 12, 16] { let s = |t: f64| 4.0*(t/2.0).sin().powi(2);
        let big: Vec<f64> = (0..6*l).map(|k| s(2.0*PI*k as f64/(6*l) as f64)).collect(); let sm: Vec<f64> = (0..2*l).map(|m| s(PI*m as f64/l as f64)).collect();
        let mut sum = 0.0; for a in 0..2*l { for b in 0..2*l { if a%2 == 0 && b%2 == 0 { continue; } for k2 in 0..6*l { let r = sm[a]+sm[b]+big[k2];
            let mut t = 0.0; for k1 in 0..6*l { t += if k1%2 == 0 { 1.0 } else { -1.0 }*(r+big[k1]).ln(); } sum += t; } } }
        println!("          M = 1, short side {:2}: k = {:.7}", l, -sum); }
}
