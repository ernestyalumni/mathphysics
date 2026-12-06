// Exact check of the closed-torus character formula Z_A = sum_rho a_rho^A
// (dimension exponent F - E + V = 0) used in the SU(2) paragraph of YM-R68b.
//
// The SU(2) derivation uses only Schur orthogonality, which holds verbatim for any
// compact group. Here it is tested exactly on the quaternion group Q8 (a subgroup of
// SU(2) on which the spin-1/2 character is irreducible) and on S3, for every torus
// shape of area 1..8 (Q8) or 1..9 (S3). Z is computed by raw summation over all link
// assignments for E <= 8 links and by maximal-tree gauge fixing otherwise; both
// methods are cross-checked where both run. The plaquette convention is the pinned
// source's `square i j = [pos i, pos j, neg i, neg j]`. Exponents 0, +-1, +-2 on d_rho
// are compared, so the test discriminates the dimension exponent.
//
// Build and run (standard library only):
//   rustc --edition=2021 -C opt-level=3 torus_characters.rs -o <private>/torus_characters

fn gcd(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Frac(i128, i128);
impl Frac {
    fn new(n: i128, d: i128) -> Frac {
        assert!(d != 0);
        let g = gcd(n, d).max(1);
        let s = if d < 0 { -1 } else { 1 };
        Frac(s * n / g, s * d / g)
    }
    fn add(self, o: Frac) -> Frac {
        Frac::new(self.0 * o.1 + o.0 * self.1, self.1 * o.1)
    }
    fn mul(self, o: Frac) -> Frac {
        Frac::new(self.0 * o.0, self.1 * o.1)
    }
    fn pow(self, k: u32) -> Frac {
        (0..k).fold(Frac(1, 1), |acc, _| acc.mul(self))
    }
}

struct Group {
    name: &'static str,
    mul: Vec<Vec<usize>>,
    inv: Vec<usize>,
    class: Vec<usize>,
    // characters per irrep, indexed by class; dims
    chars: Vec<Vec<i128>>,
    k: Vec<i128>, // class function values per class
}

fn quaternion_group() -> Group {
    // elements: (w,x,y,z) with exactly one entry +-1
    let mut el: Vec<[i32; 4]> = Vec::new();
    for pos in 0..4 {
        for s in [1, -1] {
            let mut q = [0; 4];
            q[pos] = s;
            el.push(q);
        }
    }
    let hamilton = |a: [i32; 4], b: [i32; 4]| -> [i32; 4] {
        [
            a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
            a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0],
        ]
    };
    let idx = |q: [i32; 4]| el.iter().position(|&e| e == q).unwrap();
    let n = el.len();
    let mul: Vec<Vec<usize>> = (0..n).map(|i| (0..n).map(|j| idx(hamilton(el[i], el[j]))).collect()).collect();
    let inv: Vec<usize> = (0..n).map(|i| (0..n).find(|&j| mul[i][j] == idx([1, 0, 0, 0])).unwrap()).collect();
    // classes: {1}, {-1}, {+-i}, {+-j}, {+-k}
    let class: Vec<usize> = el.iter().map(|q| {
        if *q == [1, 0, 0, 0] { 0 } else if *q == [-1, 0, 0, 0] { 1 } else if q[1] != 0 { 2 } else if q[2] != 0 { 3 } else { 4 }
    }).collect();
    let chars = vec![
        vec![1, 1, 1, 1, 1],
        vec![1, 1, 1, -1, -1],
        vec![1, 1, -1, 1, -1],
        vec![1, 1, -1, -1, 1],
        vec![2, -2, 0, 0, 0], // spin 1/2: trace of the 2x2 matrix = 2w
    ];
    // check the spin-1/2 character against 2w
    for (i, q) in el.iter().enumerate() {
        assert_eq!(chars[4][class[i]], 2 * q[0] as i128);
    }
    Group { name: "Q8", mul, inv, class, chars, k: vec![7, 1, 2, 3, 5] }
}

fn symmetric_group() -> Group {
    let mut el: Vec<[usize; 3]> = Vec::new();
    for a in 0..3 {
        for b in 0..3 {
            for c in 0..3 {
                if a != b && b != c && a != c {
                    el.push([a, b, c]);
                }
            }
        }
    }
    let compose = |p: [usize; 3], q: [usize; 3]| [p[q[0]], p[q[1]], p[q[2]]];
    let idx = |p: [usize; 3]| el.iter().position(|&e| e == p).unwrap();
    let n = el.len();
    let mul: Vec<Vec<usize>> = (0..n).map(|i| (0..n).map(|j| idx(compose(el[i], el[j]))).collect()).collect();
    let inv: Vec<usize> = (0..n).map(|i| (0..n).find(|&j| mul[i][j] == idx([0, 1, 2])).unwrap()).collect();
    let class: Vec<usize> = el.iter().map(|p| {
        let fixed = (0..3).filter(|&i| p[i] == i).count();
        match fixed { 3 => 0, 1 => 1, 0 => 2, _ => unreachable!() }
    }).collect();
    let chars = vec![vec![1, 1, 1], vec![1, -1, 1], vec![2, 0, -1]];
    Group { name: "S3", mul, inv, class, chars, k: vec![5, 2, 1] }
}

impl Group {
    fn order(&self) -> usize {
        self.mul.len()
    }
    fn check_orthogonality(&self) {
        let n = self.order() as i128;
        for r in &self.chars {
            for s in &self.chars {
                let sum: i128 = (0..self.order()).map(|g| r[self.class[g]] * s[self.class[g]]).sum();
                assert!(sum == 0 || (sum == n && r == s));
            }
        }
        let dims: i128 = self.chars.iter().map(|r| r[0] * r[0]).sum();
        assert_eq!(dims, n);
    }
    /// a_rho = (1/(d_rho |G|)) sum_g k(g) chi_rho(g)  (characters real here)
    fn coefficients(&self) -> Vec<(i128, Frac)> {
        self.chars.iter().map(|r| {
            let s: i128 = (0..self.order()).map(|g| self.k[self.class[g]] * r[self.class[g]]).sum();
            (r[0], Frac::new(s, r[0] * self.order() as i128))
        }).collect()
    }
    /// sum over assignments of the free links (others fixed to identity) of prod_p k(U_p)
    fn torus_sum(&self, l0: usize, l1: usize, fixed_identity: &[bool]) -> i128 {
        let e = 2 * l0 * l1;
        let link = |x: usize, y: usize, d: usize| 2 * ((y % l1) * l0 + (x % l0)) + d;
        let free: Vec<usize> = (0..e).filter(|&i| !fixed_identity[i]).collect();
        let id = (0..self.order()).find(|&g| self.class[g] == 0).unwrap();
        let mut u = vec![id; e];
        let n = self.order();
        let mut counter = vec![0usize; free.len()];
        let faces: Vec<[usize; 4]> = (0..l1).flat_map(|y| (0..l0).map(move |x| (x, y)))
            .map(|(x, y)| [link(x, y, 0), link(x + 1, y, 1), link(x, y + 1, 0), link(x, y, 1)]).collect();
        let mut total: i128 = 0;
        loop {
            for (j, &f) in free.iter().enumerate() {
                u[f] = counter[j];
            }
            let mut w: i128 = 1;
            for f in &faces {
                // U(x,0) U(x+e0,1) U(x+e1,0)^-1 U(x,1)^-1
                let g = self.mul[self.mul[self.mul[u[f[0]]][u[f[1]]]][self.inv[u[f[2]]]]][self.inv[u[f[3]]]];
                w *= self.k[self.class[g]];
            }
            total += w;
            // increment
            let mut j = 0;
            loop {
                if j == free.len() {
                    return total;
                }
                counter[j] += 1;
                if counter[j] < n {
                    break;
                }
                counter[j] = 0;
                j += 1;
            }
        }
    }
    fn z_raw(&self, l0: usize, l1: usize) -> Frac {
        let e = 2 * l0 * l1;
        let s = self.torus_sum(l0, l1, &vec![false; e]);
        Frac::new(s, (self.order() as i128).pow(e as u32))
    }
    fn z_gauge_fixed(&self, l0: usize, l1: usize) -> Frac {
        let e = 2 * l0 * l1;
        let link = |x: usize, y: usize, d: usize| 2 * (y * l0 + x) + d;
        let mut fixed = vec![false; e];
        // maximal tree: horizontal chains in every row plus one vertical spine
        for y in 0..l1 {
            for x in 0..l0 - 1 {
                fixed[link(x, y, 0)] = true;
            }
        }
        for y in 0..l1 - 1 {
            fixed[link(0, y, 1)] = true;
        }
        let tree = fixed.iter().filter(|&&b| b).count();
        assert_eq!(tree, l0 * l1 - 1);
        let s = self.torus_sum(l0, l1, &fixed);
        Frac::new(s, (self.order() as i128).pow((e - tree) as u32))
    }
}

fn main() {
    for (g, max_area) in [(quaternion_group(), 8usize), (symmetric_group(), 9usize)] {
        g.check_orthogonality();
        let coeffs = g.coefficients();
        println!("{}: |G| = {}, class function k = {:?}", g.name, g.order(), g.k);
        for (d, a) in &coeffs {
            println!("  irrep dim {d}: a = {}/{}", a.0, a.1);
        }
        for area in 1..=max_area {
            let mut values = Vec::new();
            for l0 in 1..=area {
                if area % l0 != 0 {
                    continue;
                }
                let l1 = area / l0;
                let fixed = g.z_gauge_fixed(l0, l1);
                let method = if 2 * area <= 8 {
                    let raw = g.z_raw(l0, l1);
                    assert_eq!(raw, fixed, "raw and gauge-fixed sums disagree");
                    "raw = gauge-fixed"
                } else {
                    "gauge-fixed"
                };
                values.push(((l0, l1), fixed, method));
            }
            let predict = |exp: i32| -> Frac {
                coeffs.iter().fold(Frac(0, 1), |acc, (d, a)| {
                    let dpow = if exp >= 0 { Frac(d.pow(exp as u32), 1) } else { Frac(1, d.pow((-exp) as u32)) };
                    acc.add(dpow.mul(a.pow(area as u32)))
                })
            };
            let p0 = predict(0);
            for ((l0, l1), z, method) in &values {
                assert_eq!(*z, p0, "torus {l0}x{l1} disagrees with sum_rho a_rho^A");
                println!("  A={area} torus {l0}x{l1}: Z = {}/{} ({method}) = sum a^A", z.0, z.1);
            }
            for exp in [-2, -1, 1, 2] {
                assert_ne!(predict(exp), p0, "exponent {exp} not discriminated");
            }
        }
        println!("  all shapes agree with exponent 0; exponents -2,-1,1,2 are excluded at every area");
    }
}
