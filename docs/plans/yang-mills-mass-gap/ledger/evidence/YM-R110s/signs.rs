// signs.rs: the lines of center signs in the sixteen terms of Lemma 3 of YM-R110xv, checked plaquette by plaquette.
//
// Lattice n x n x 2 x 2 with four cells (directions 1, 2 cut at 0 and n/2), SU(2) fields, twist -1 on one stack of the
// plane (3,4) (class a). For a set A of cells the term has a detector in the cells of A and a flipped (1,2)-stack in the
// others. The substitution is U = nu_A s V: s is a field of signs on links with curl -1 exactly at the four centers, and
// nu_A is an arbitrary SU(2) field (not a nice vortex) on the links of the cores of the cells in A.
//
// Claims, for random V and random nu:
//  (1) every plaquette that does not touch a core of a cell in A has the same weight eps_p a_0 as in class a with the field V;
//  (2) S_A(U) - (sum over c in A of the change of the terms with support in the window of c) = S_a(V), for all sixteen A;
//  (3) in each window the signs s differ from a straight line of signs (center -> right edge of the window) by a center gauge
//      transformation of the window, so the detector of a cell does not depend on the lines outside.
//  (4) control: with the line of signs of the second row left out, (2) fails for every A that does not contain both cells
//      of this row. (If it contains both, the line only joins two cores that are replaced anyway, and (2) stays true. The
//      first version of this program asked for a failure for every A and therefore printed FAIL.)
// Build: rustc -O signs.rs
type Q = [f64; 4];
fn mul(a: Q, b: Q) -> Q {
    [
        a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
        a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
        a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
        a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
    ]
}
fn inv(a: Q) -> Q {
    [a[0], -a[1], -a[2], -a[3]]
}
fn sc(s: f64, a: Q) -> Q {
    [s * a[0], s * a[1], s * a[2], s * a[3]]
}
struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn q(&mut self) -> Q {
        loop {
            let a = [2.0 * self.u() - 1.0, 2.0 * self.u() - 1.0, 2.0 * self.u() - 1.0, 2.0 * self.u() - 1.0];
            let r = a.iter().map(|x| x * x).sum::<f64>();
            if r > 0.01 && r < 1.0 {
                return sc(1.0 / r.sqrt(), a);
            }
        }
    }
}
struct Lat {
    n: usize,
}
impl Lat {
    fn dim(&self, m: usize) -> usize {
        if m < 2 {
            self.n
        } else {
            2
        }
    }
    fn vol(&self) -> usize {
        self.n * self.n * 4
    }
    fn idx(&self, x: [usize; 4]) -> usize {
        x[0] + self.n * (x[1] + self.n * (x[2] + 2 * x[3]))
    }
    fn site(&self, i: usize) -> [usize; 4] {
        let n = self.n;
        [i % n, (i / n) % n, (i / (n * n)) % 2, i / (2 * n * n)]
    }
    fn up(&self, mut x: [usize; 4], m: usize) -> [usize; 4] {
        x[m] = (x[m] + 1) % self.dim(m);
        x
    }
    fn plaq(&self, u: &[Q], x: [usize; 4], m: usize, k: usize) -> Q {
        let e = |y: [usize; 4], a: usize| u[4 * self.idx(y) + a];
        mul(mul(e(x, m), e(self.up(x, m), k)), mul(inv(e(self.up(x, k), m)), inv(e(x, k))))
    }
}
fn main() {
    let mut rng = Rng(20261225);
    let (mut worst1, mut worst2, mut smallest4, mut largest5) = (0f64, 0f64, f64::MAX, 0f64);
    let (mut terms, mut plaqs) = (0usize, 0usize);
    let mut ok3 = true;
    let mut all4: Vec<f64> = Vec::new();
    for &n in &[12usize, 16, 20] {
        let l = Lat { n };
        let h = n / 2;
        // center plaquette (lower left corner) of the four cells, and the reflected positions
        let c: Vec<[usize; 2]> = vec![[h / 2 - 1, h / 2 - 1], [n - h / 2, h / 2 - 1], [h / 2 - 1, n - h / 2], [n - h / 2, n - h / 2]];
        let cell = |x: usize, y: usize| (if x < h { 0 } else { 1 }) + 2 * (if y < h { 0 } else { 1 });
        // the core of a cell: sites within distance 1 of the center plaquette
        let core = |q: usize, x: usize, y: usize| {
            let (a, b) = (c[q][0] as i64, c[q][1] as i64);
            let (x, y) = (x as i64, y as i64);
            x >= a - 1 && x <= a + 2 && y >= b - 1 && y <= b + 2
        };
        // signs: direction-2 links at (x, y) with y = row of the centers, x between the two centers of the row
        let sign = |x: usize, y: usize, m: usize, drop: bool| -> f64 {
            if m != 1 {
                return 1.0;
            }
            for r in 0..2 {
                if drop && r == 1 {
                    continue;
                }
                let (p, q) = (2 * r, 2 * r + 1);
                if y == c[p][1] && x > c[p][0] && x <= c[q][0] {
                    return -1.0;
                }
            }
            1.0
        };
        // (3) signs in one window against a straight line from the center to the right edge of the window
        for q in 0..4 {
            let (x0, y0) = (if q % 2 == 0 { 0 } else { h }, if q / 2 == 0 { 0 } else { h });
            let line = |x: usize, y: usize| if y == c[q][1] && x > c[q][0] { -1.0 } else { 1.0 };
            // ratio on direction-2 links; direction-1 links carry no sign; look for g(x,y) with g(x,y) g(x,y+1) = ratio, g(x,y) = g(x+1,y)
            let mut g = vec![vec![1.0; h]; h];
            for y in 0..h - 1 {
                for x in 0..h {
                    g[x][y + 1] = g[x][y] * sign(x0 + x, y0 + y, 1, false) * line(x0 + x, y0 + y);
                }
            }
            for y in 0..h {
                for x in 0..h - 1 {
                    if g[x][y] != g[x + 1][y] {
                        ok3 = false;
                    }
                }
            }
        }
        for _ in 0..6 {
            let v: Vec<Q> = (0..4 * l.vol()).map(|_| rng.q()).collect();
            let nu: Vec<Q> = (0..4 * l.vol()).map(|_| rng.q()).collect();
            let eps34 = |x: [usize; 4]| if x[2] == 1 && x[3] == 1 { -1.0 } else { 1.0 };
            for a in 0..16usize {
                for drop in [false, true] {
                    let mut u = v.clone();
                    let mut half = v.clone(); // s V, without nu
                    for i in 0..l.vol() {
                        let x = l.site(i);
                        for m in 0..4 {
                            let y = l.up(x, m);
                            let s = sign(x[0], x[1], m, drop);
                            half[4 * i + m] = sc(s, v[4 * i + m]);
                            let q = cell(x[0], x[1]);
                            let inside = core(q, x[0], x[1]) && core(q, y[0], y[1]);
                            u[4 * i + m] = if a >> q & 1 == 1 && inside { mul(nu[4 * i + m], v[4 * i + m]) } else { half[4 * i + m] };
                        }
                    }
                    let (mut su, mut sv, mut change) = (0.0, 0.0, 0.0);
                    for i in 0..l.vol() {
                        let x = l.site(i);
                        for m in 0..4 {
                            for k in m + 1..4 {
                                let twist = if (m, k) == (2, 3) { eps34(x) } else { 1.0 };
                                let mut flip = 1.0;
                                if (m, k) == (0, 1) {
                                    for q in 0..4 {
                                        if a >> q & 1 == 0 && x[0] == c[q][0] && x[1] == c[q][1] {
                                            flip = -1.0;
                                        }
                                    }
                                }
                                let pu = twist * flip * l.plaq(&u, x, m, k)[0];
                                let pv = twist * l.plaq(&v, x, m, k)[0];
                                su += pu;
                                sv += pv;
                                let corners = [x, l.up(x, m), l.up(x, k), l.up(l.up(x, m), k)];
                                let touches = |q: usize| corners.iter().any(|y| core(q, y[0], y[1]));
                                let q = cell(x[0], x[1]);
                                if a >> q & 1 == 1 && touches(q) {
                                    change += pu - pv;
                                } else if !drop {
                                    worst1 = worst1.max((pu - pv).abs());
                                    plaqs += 1;
                                }
                            }
                        }
                    }
                    let d = (su - change - sv).abs();
                    if drop {
                        if a & 12 == 12 {
                            largest5 = largest5.max(d);
                        } else {
                            smallest4 = smallest4.min(d);
                            all4.push(d);
                        }
                    } else {
                        worst2 = worst2.max(d);
                        terms += 1;
                    }
                }
            }
        }
    }
    all4.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let median = all4[all4.len() / 2];
    println!("(1) {} plaquettes outside the cores of A: largest difference of the weights {:.1e}", plaqs, worst1);
    println!("(2) {} terms (sixteen sets A, 18 random fields): largest |S_A(U) - changes - S_a(V)| = {:.1e}", terms, worst2);
    println!("(3) signs in a window = straight line up to a center gauge transformation: {}", ok3);
    println!("(4) control, line of the second row left out: smallest difference {:.1e} (median {:.2}) if a cell of this row is not in A, largest {:.1e} if both are", smallest4, median, largest5);
    let pass = worst1 < 1e-12 && worst2 < 1e-9 && ok3 && smallest4 > 1e-3 && largest5 < 1e-9;
    println!("{}", if pass { "PASS" } else { "FAIL" });
}
