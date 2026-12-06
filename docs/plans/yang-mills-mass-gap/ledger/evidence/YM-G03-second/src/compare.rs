//! Comparison with the first derivation and with the G03b note (added after commit 1;
//! it recomputes their checkable numbers with this crate and leaves the derivation
//! sections unchanged). Run with `run.sh compare`.
use crate::alg::{mask, Quat, ALL, TR};
use crate::chars;
use crate::field::{q, qf, qi, ser_div, ser_fmt, Ring, Q};
use crate::gauge::exp_b_t1;
use crate::o3;

fn fact(n: usize) -> Q {
    (1..=n).fold(qi(1), |f, i| f * qi(i as i64))
}

/// Modified Bessel I_n by its power series.
fn bessel_i(n: usize, b: f64) -> f64 {
    let mut t = (b / 2.0).powi(n as i32);
    for j in 1..=n {
        t /= j as f64;
    }
    let mut s = 0.0;
    for k in 0..200 {
        if k > 0 {
            t *= (b / 2.0) * (b / 2.0) / (k as f64 * (k + n) as f64);
        }
        s += t;
    }
    s
}

pub fn run() {
    println!("== Comparison with the first derivation and with G03b ==");
    o3::comparison_path();

    println!("-- SU(2) local trace control at P = (1,1,1,1)/2, b = 1, pattern (e1,e2,e1,e2) --");
    let p = Quat([q(1, 2), q(1, 2), q(1, 2), q(1, 2)]);
    let e = |j: usize| -> Quat<Q> {
        let mut c = [qi(0), qi(0), qi(0), qi(0)];
        c[j] = qi(1);
        Quat(c)
    };
    let bt = TR::linear(&[(1, e(1)), (2, e(2)), (3, e(1)), (4, e(2))]);
    let h = TR::constant(p.clone()).mul(&bt.exp_nil());
    let co = |s: usize| h.0[s].re();
    println!(
        "  D_1 H = {}, D_13 H = {}, D_123 H = {}, D_1234 H = {}",
        co(mask(&[1])),
        co(mask(&[1, 3])),
        co(mask(&[1, 2, 3])),
        co(ALL)
    );

    println!("-- mixed fourth coefficient of the induced log at U = 1, V = (3+4e3)/5, L on U --");
    let one = Quat::<Q>::one();
    let v = Quat([q(3, 5), qi(0), qi(0), q(4, 5)]);
    let a = TR::linear(&[(1, e(1)), (2, e(2)), (3, e(1)), (4, e(2))]);
    let c0 = TR::<Quat<Q>>::zero();
    let b = exp_b_t1(&one, &v, &a, &c0).log_unip(true);
    let x = &b.0[ALL];
    println!("  D_1234 B = ({}, {}, {}, {})", x.0[0], x.0[1], x.0[2], x.0[3]);

    println!("-- G03b (8a) character formula for the response, against r1, r2 of section chars --");
    let c1 = chars::t1_coeffs(120);
    let c2 = chars::t2_coeffs(100);
    for bb in [0.25f64, 1.0, 4.0] {
        let mut n1 = 0.0;
        let mut d1 = 0.0;
        let mut n2 = 0.0;
        let mut d2 = 0.0;
        for j in 0..60usize {
            let cj = bessel_i(j, bb) - bessel_i(j + 2, bb);
            let dj = (j + 1) as f64;
            let m2 = (j * (j + 2)) as f64 / 3.0;
            n1 += cj / dj * m2;
            d1 += cj / dj;
            n2 += (cj / dj).powi(2) * m2;
            d2 += (cj / dj).powi(2);
        }
        let a1 = c1.values(bb);
        let a2 = c2.values(bb);
        let r1 = bb * a1.tau1 - bb * bb / 3.0 * (1.0 - a1.tau2);
        let r2 = bb * a2.tau1 - bb * bb / 3.0 * (1.0 - a2.tau2);
        println!(
            "  b = {:4.2}: (8a) T1 {:.12} vs r1 {:.12};  (8a) T2 {:.12} vs r2 {:.12}",
            bb,
            n1 / d1,
            r1,
            n2 / d2,
            r2
        );
    }

    println!("-- G03b one-cell sector ratio from Z1(x) = (e^x - I0(x))/x --");
    let k = 9;
    // r = t_-/t_+ = (cosh x - I0(x)) / sinh x, exact series.
    let mut num = vec![qi(0); k + 2];
    let mut den = vec![qi(0); k + 2];
    for n in 0..(k + 2) {
        if n % 2 == 0 {
            let kk = n / 2;
            let i0 = qi(1) / (Q::from_integer(num_bigint::BigInt::from(4).pow(kk as u32)) * fact(kk) * fact(kk));
            num[n] = qi(1) / fact(n) - i0;
        } else {
            den[n] = qi(1) / fact(n);
        }
    }
    // divide by x: shift numerator and denominator down by one power
    let num1: Vec<Q> = num[1..].to_vec();
    let den1: Vec<Q> = den[1..].to_vec();
    let r = ser_div(&num1, &den1);
    println!("  r(x) = {}", ser_fmt(&r[..6]));
    let mut moms = Vec::new();
    for n in 1..=4 {
        moms.push(chars::mom1(n).to_string());
    }
    println!("  Haar moments E[tau^n], n = 1..4: {:?}", moms);
    let _ = qf(&qi(0));
}
