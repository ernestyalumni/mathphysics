//! Acceptance check: the O(3) case of N1 Section 2, eqs. (2.10)-(2.14) and Lemma 2.1,
//! on a path with two pinned and two integrated spins, exactly, order by order in b.
use crate::alg::{mask, subset_name, Mat3, ALL, TR};
use crate::engine::twisted_ratio;
use crate::field::{q, qi, ser_fmt, ser_is_zero, Ring, Q};
use crate::poly::{Moments, Poly};


pub fn gen(which: usize) -> Mat3<Q> {
    // a, b, c: cross product with e1, e2, e3.
    let rows: [[i64; 3]; 3] = match which {
        1 => [[0, 0, 0], [0, 0, -1], [0, 1, 0]],
        2 => [[0, 0, 1], [0, 0, 0], [-1, 0, 0]],
        _ => [[0, -1, 0], [1, 0, 0], [0, 0, 0]],
    };
    Mat3::from_fn(|i, j| qi(rows[i][j]))
}

struct Graph {
    spins: Vec<[Poly; 3]>,
    edges: Vec<(usize, usize, Q)>,
}

fn graph() -> Graph {
    let p0 = [q(2, 3), q(1, 3), q(2, 3)];
    let p3 = [q(2, 7), q(3, 7), q(6, 7)];
    let c = |v: &[Q; 3]| -> [Poly; 3] {
        [
            Poly::constant(v[0].clone()),
            Poly::constant(v[1].clone()),
            Poly::constant(v[2].clone()),
        ]
    };
    let s = |base: usize| -> [Poly; 3] { [Poly::var(base), Poly::var(base + 1), Poly::var(base + 2)] };
    Graph {
        spins: vec![c(&p0), s(0), s(3), c(&p3)],
        edges: vec![(0, 1, q(1, 1)), (1, 2, q(1, 2)), (2, 3, q(2, 1))],
    }
}

/// `E(t) = sum_e w_e s_x^T M_e(t) s_y`.
fn energy(g: &Graph, m: &[TR<Mat3<Q>>]) -> TR<Poly> {
    let mut e = TR::<Poly>::zero();
    for (idx, (x, y, w)) in g.edges.iter().enumerate() {
        for s in 0..16 {
            let mat = &m[idx].0[s];
            if mat.is_zero() {
                continue;
            }
            let mut p = Poly::zero();
            for i in 0..3 {
                for j in 0..3 {
                    if mat.0[i][j].is_zero() {
                        continue;
                    }
                    let coef = &mat.0[i][j] * w;
                    p = p.add(&g.spins[*x][i].mul(&g.spins[*y][j]).scale(&coef));
                }
            }
            e.0[s] = e.0[s].add(&p);
        }
    }
    e
}

fn w_of_twist(g: &Graph, twist: &[TR<Mat3<Q>>], k: usize, m: &mut Moments) -> Vec<Vec<Q>> {
    let mats: Vec<TR<Mat3<Q>>> = twist.iter().map(|a| a.exp_nil()).collect();
    twisted_ratio(&energy(g, &mats), k, m)
}

/// Mixed second derivative `D^2 W(Y, Y')` for two fixed edge fields.
fn d2w(g: &Graph, y: &[Mat3<Q>], yp: &[Mat3<Q>], k: usize, m: &mut Moments) -> Vec<Q> {
    let twist: Vec<TR<Mat3<Q>>> = y
        .iter()
        .zip(yp.iter())
        .map(|(a, b)| TR::linear(&[(1, a.clone()), (2, b.clone())]))
        .collect();
    w_of_twist(g, &twist, k, m)[mask(&[1, 2])].clone()
}

fn s_form(f: &[Q; 4], h: &[Q; 4], x: usize, y: usize) -> Q {
    (&f[x] * &h[y] - &h[x] * &f[y]) * q(1, 2)
}

fn mat_eq(a: &Mat3<Q>, b: &Mat3<Q>) -> bool {
    a.sub(b).is_zero()
}

pub fn run() -> bool {
    println!("== O(3) acceptance check (N1 Section 2) ==");
    let k = 6;
    let g = graph();
    let mut m = Moments::new(&[(0, 3), (3, 3)]);
    let (a, b, c) = (gen(1), gen(2), gen(3));
    let comm_ok = mat_eq(&a.mul(&b).sub(&b.mul(&a)), &c);
    println!("[a,b] = c: {}", if comm_ok { "PASS" } else { "FAIL" });
    let mut all_ok = comm_ok;

    // Vertex functions on vertices 0..3; zero on the pinned vertices 0 and 3.
    let f: [[Q; 4]; 4] = [
        [qi(0), qi(1), qi(2), qi(0)],
        [qi(0), qi(3), qi(-1), qi(0)],
        [qi(0), qi(-2), q(1, 2), qi(0)],
        [qi(0), qi(2), qi(-3), qi(0)],
    ];
    let gens = [a.clone(), b.clone(), a.clone(), b.clone()];
    let pot = |x: usize| -> TR<Mat3<Q>> {
        TR::linear(&[
            (1, gens[0].scale(&f[0][x])),
            (2, gens[1].scale(&f[1][x])),
            (3, gens[2].scale(&f[2][x])),
            (4, gens[3].scale(&f[3][x])),
        ])
    };
    let mut lin = Vec::new();
    let mut bfield = Vec::new();
    for (x, y, _) in &g.edges {
        let (fx, fy) = (pot(*x), pot(*y));
        let df = fy.sub(&fx);
        let prod = fx.exp_nil().mul(&df.exp_nil()).mul(&fy.neg().exp_nil());
        lin.push(df);
        bfield.push(prod.log_unip(true));
    }
    // (2.11): no linear term; mixed second derivative S(f_r,f_s)[g_r,g_s].
    let mut ok211 = true;
    let mut ok212 = true;
    for (ei, (x, y, _)) in g.edges.iter().enumerate() {
        for r in 1..=4 {
            ok211 &= bfield[ei].0[mask(&[r])].is_zero();
        }
        for r in 1..=4 {
            for s in (r + 1)..=4 {
                let br = gens[r - 1].mul(&gens[s - 1]).sub(&gens[s - 1].mul(&gens[r - 1]));
                let expect = br.scale(&s_form(&f[r - 1], &f[s - 1], *x, *y));
                ok211 &= mat_eq(&bfield[ei].0[mask(&[r, s])], &expect);
            }
        }
        ok212 &= bfield[ei].0[ALL].is_zero();
    }
    println!(
        "(2.11) DB_e = 0 and D_rs B_e = S(f_r,f_s)_e [g_r,g_s] on every edge, all pairs r<s: {}",
        if ok211 { "PASS" } else { "FAIL" }
    );
    println!(
        "(2.12) D_1234 B_e = 0 for generator pattern (a,b,a,b), every edge: {}",
        if ok212 { "PASS" } else { "FAIL" }
    );
    let nonzero3: Vec<String> = (0..16)
        .filter(|s| (*s as u32).count_ones() == 3 && !bfield[1].0[*s].is_zero())
        .map(subset_name)
        .collect();
    println!(
        "  (non-vacuity) third-order coefficients of B on the middle edge that are nonzero: {:?}",
        nonzero3
    );
    all_ok &= ok211 && ok212;

    // (2.10) at fourth order: W(dF) = W(B) for every t-coefficient, every order in b.
    let w_lin = w_of_twist(&g, &lin, k, &mut m);
    let w_b = w_of_twist(&g, &bfield, k, &mut m);
    let mut ok210 = true;
    for s in 0..16 {
        ok210 &= w_lin[s] == w_b[s];
    }
    println!(
        "(2.10) W(dF) = W(B): all 16 multilinear coefficients agree through b^{}: {}",
        k,
        if ok210 { "PASS" } else { "FAIL" }
    );
    println!("  D^4 W(u1 a, u2 b, u3 a, u4 b) = {}", ser_fmt(&w_lin[ALL]));
    all_ok &= ok210;

    // (2.14): D^4 W = D^2W(B_12,B_34) + D^2W(B_14,B_23) (13|24 and D_1234 B vanish).
    let field = |s: usize| -> Vec<Mat3<Q>> { bfield.iter().map(|bf| bf.0[s].clone()).collect() };
    let p1234 = d2w(&g, &field(mask(&[1, 2])), &field(mask(&[3, 4])), k, &mut m);
    let p1423 = d2w(&g, &field(mask(&[1, 4])), &field(mask(&[2, 3])), k, &mut m);
    let rhs: Vec<Q> = p1234.iter().zip(p1423.iter()).map(|(x, y)| x + y).collect();
    let ok214 = rhs == w_lin[ALL];
    println!(
        "(2.14) D^4 W = D^2W(S12 c, S34 c) + D^2W(S14 c, S32 c) through b^{}: {}",
        k,
        if ok214 { "PASS" } else { "FAIL" }
    );
    println!("  pairing 12|34 = {}", ser_fmt(&p1234));
    println!("  pairing 14|23 = {}", ser_fmt(&p1423));
    all_ok &= ok214;

    // Lemma 2.1: W(t (df) g) = 1, so D^2W((df)g,(df)g) = 0; gradient invariance R(h,df)=0.
    let mut ok21 = true;
    for (gi, gg) in [(1usize, &a), (3usize, &c)] {
        let df: Vec<Mat3<Q>> = g
            .edges
            .iter()
            .map(|(x, y, _)| gg.scale(&(&f[0][*y] - &f[0][*x])))
            .collect();
        let d2 = d2w(&g, &df, &df, k, &mut m);
        ok21 &= ser_is_zero(&d2);
        println!(
            "Lemma 2.1 display: D^2W((df)g,(df)g) for g = generator {} vanishes through b^{}: {}",
            gi,
            k,
            if ser_is_zero(&d2) { "PASS" } else { "FAIL" }
        );
    }
    let h = [qi(1), qi(-2), q(3, 2)];
    let hc: Vec<Mat3<Q>> = h.iter().map(|x| c.scale(x)).collect();
    let dfc: Vec<Mat3<Q>> = g
        .edges
        .iter()
        .map(|(x, y, _)| c.scale(&(&f[1][*y] - &f[1][*x])))
        .collect();
    let rgrad = d2w(&g, &hc, &dfc, k, &mut m);
    let rhh = d2w(&g, &hc, &hc, k, &mut m);
    println!(
        "gradient invariance R(h, df) = 0 through b^{}: {}",
        k,
        if ser_is_zero(&rgrad) { "PASS" } else { "FAIL" }
    );
    println!("  (non-vacuity) D^2W(hc,hc) = -R(h,h) = {}", ser_fmt(&rhh));
    ok21 &= ser_is_zero(&rgrad) && !ser_is_zero(&rhh);
    all_ok &= ok21;
    let _ = Q::zero();
    println!(
        "O(3) acceptance: {}",
        if all_ok { "PASS (all identities exact)" } else { "FAIL" }
    );
    all_ok
}

/// Comparison with the first derivation (added after commit 1; not part of the
/// derivation above). Its three-bond path: both endpoints pinned to e1, unit couplings,
/// F_x = (t1+t3) a at the first free site and F_y = (t2+t4) b at the second.
pub fn comparison_path() {
    println!("-- O(3) three-bond path of the first derivation --");
    let k = 6;
    let e1 = [qi(1), qi(0), qi(0)];
    let c = |v: &[Q; 3]| -> [Poly; 3] {
        [Poly::constant(v[0].clone()), Poly::constant(v[1].clone()), Poly::constant(v[2].clone())]
    };
    let s = |base: usize| -> [Poly; 3] { [Poly::var(base), Poly::var(base + 1), Poly::var(base + 2)] };
    let g = Graph {
        spins: vec![c(&e1), s(0), s(3), c(&e1)],
        edges: vec![(0, 1, qi(1)), (1, 2, qi(1)), (2, 3, qi(1))],
    };
    let mut m = Moments::new(&[(0, 3), (3, 3)]);
    let (a, b) = (gen(1), gen(2));
    let f: [[Q; 4]; 4] = [
        [qi(0), qi(1), qi(0), qi(0)],
        [qi(0), qi(0), qi(1), qi(0)],
        [qi(0), qi(1), qi(0), qi(0)],
        [qi(0), qi(0), qi(1), qi(0)],
    ];
    let gens = [a.clone(), b.clone(), a, b];
    let pot = |x: usize| -> TR<Mat3<Q>> {
        TR::linear(&[
            (1, gens[0].scale(&f[0][x])),
            (2, gens[1].scale(&f[1][x])),
            (3, gens[2].scale(&f[2][x])),
            (4, gens[3].scale(&f[3][x])),
        ])
    };
    let mut lin = Vec::new();
    let mut bf = Vec::new();
    for (x, y, _) in &g.edges {
        let (fx, fy) = (pot(*x), pot(*y));
        let df = fy.sub(&fx);
        let prod = fx.exp_nil().mul(&df.exp_nil()).mul(&fy.neg().exp_nil());
        lin.push(df);
        bf.push(prod.log_unip(true));
    }
    let eb = bf[1].exp_nil();
    println!("  middle bond: D_12 B = c/2: {}", bf[1].0[mask(&[1, 2])].sub(&gen(3).scale(&q(1, 2))).is_zero());
    println!("  middle bond: D_1234 B = 0: {}", bf[1].0[ALL].is_zero());
    println!("  middle bond: D_1234 (exp B)_11 = {}", eb.0[ALL].0[0][0]);
    let w = w_of_twist(&g, &lin, k, &mut m);
    println!("  D_1234 W(dF) = {}", ser_fmt(&w[ALL]));
    let field = |s: usize| -> Vec<Mat3<Q>> { bf.iter().map(|x| x.0[s].clone()).collect() };
    let p1 = d2w(&g, &field(mask(&[1, 2])), &field(mask(&[3, 4])), k, &mut m);
    let p2 = d2w(&g, &field(mask(&[1, 4])), &field(mask(&[2, 3])), k, &mut m);
    let sum: Vec<Q> = p1.iter().zip(p2.iter()).map(|(x, y)| x + y).collect();
    println!("  sum of the two commutator Hessians = {}", ser_fmt(&sum));
}
