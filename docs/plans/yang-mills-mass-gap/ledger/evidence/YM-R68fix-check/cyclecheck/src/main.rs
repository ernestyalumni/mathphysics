//! YM-R68fix check: an independent recomputation for the distinct checker of R-21.
//!
//! [1] The winding toy: K, K~ on the connected and the trivial double cover of an n-cycle, and
//!     K^2 - K~ = 2 eta^n V_C, by three methods (brute force over tags, 2 x 2 transfer matrix,
//!     closed form of the even-subgraph expansion), for four values of eta, n = 3..8 and every
//!     output pattern V.
//! [2] The seam-cut bound of E9.4(i) on random tag models of the checker's own choosing
//!     (3 x 3 and 4 x 3 coarse tori, k = 2 and 3 tags), and the step of its proof: after the seam
//!     edges are replaced by their minima the identity K~ = K^2 holds exactly.
//! [3] The hypothesis of E9.2 is "every closed walk lifts closed", not "nothing winds": a coupled
//!     cycle of homology class (2,1) on a 2 x 5 torus lifts closed under the time double cover
//!     (identity holds) but not under the space double cover or the time triple cover.
//! [4] The cycle bounds of E9.4(ii) for k = 2 and k = 3 tags, and an alternative bound that needs
//!     no condition on k: |log(K~/K^2)| <= Delta(M) <= min_e 2 log(rho_e) prod_{f != e} tau_f.
//!     For k = 2, K^2 - K~ = 2 det M exactly, so a coupled winding cycle always breaks the identity.
//! [5] For k = 3 the hypothesis of E9.2 is not necessary: a coupled winding self-loop, and a coupled
//!     winding 2-cycle, with positive tables give K~ = K^2 on the time double cover.
//!
//! Standard library only. Exact integer arithmetic for every partition function; floating point
//! only for eigenvalues and logarithms in [4]. Written separately from the author's witness and
//! sharing no code with it.

use std::cmp::Ordering;

// ------------------------------------------------------------------ natural numbers, base 2^32

#[derive(Clone, Debug, PartialEq, Eq)]
struct Nat(Vec<u32>); // little endian, no leading zero limbs

impl Nat {
    fn from_u128(mut x: u128) -> Nat {
        let mut v = Vec::new();
        while x > 0 {
            v.push(x as u32);
            x >>= 32;
        }
        Nat(v)
    }
    fn small(x: u64) -> Nat {
        Nat::from_u128(x as u128)
    }
    fn zero() -> Nat {
        Nat(Vec::new())
    }
    fn one() -> Nat {
        Nat::small(1)
    }
    fn is_zero(&self) -> bool {
        self.0.is_empty()
    }
    fn trim(mut self) -> Nat {
        while self.0.last() == Some(&0) {
            self.0.pop();
        }
        self
    }
    fn add(&self, o: &Nat) -> Nat {
        let n = self.0.len().max(o.0.len());
        let mut r = Vec::with_capacity(n + 1);
        let mut c = 0u64;
        for i in 0..n {
            let s = *self.0.get(i).unwrap_or(&0) as u64 + *o.0.get(i).unwrap_or(&0) as u64 + c;
            r.push(s as u32);
            c = s >> 32;
        }
        if c > 0 {
            r.push(c as u32);
        }
        Nat(r).trim()
    }
    fn mul(&self, o: &Nat) -> Nat {
        if self.is_zero() || o.is_zero() {
            return Nat::zero();
        }
        let mut r = vec![0u32; self.0.len() + o.0.len()];
        for (i, &a) in self.0.iter().enumerate() {
            let mut c = 0u64;
            for (j, &b) in o.0.iter().enumerate() {
                let t = r[i + j] as u64 + a as u64 * b as u64 + c;
                r[i + j] = t as u32;
                c = t >> 32;
            }
            r[i + o.0.len()] = c as u32;
        }
        Nat(r).trim()
    }
    fn mul_small(&mut self, m: u32) {
        if m == 0 {
            self.0.clear();
            return;
        }
        let mut c = 0u64;
        for l in self.0.iter_mut() {
            let t = *l as u64 * m as u64 + c;
            *l = t as u32;
            c = t >> 32;
        }
        if c > 0 {
            self.0.push(c as u32);
        }
    }
    fn to_u128(&self) -> u128 {
        assert!(self.0.len() <= 4, "does not fit in u128");
        self.0.iter().rev().fold(0u128, |v, &l| (v << 32) | l as u128)
    }
    fn pow(&self, k: u32) -> Nat {
        (0..k).fold(Nat::one(), |z, _| z.mul(self))
    }
    fn cmp_nat(&self, o: &Nat) -> Ordering {
        if self.0.len() != o.0.len() {
            return self.0.len().cmp(&o.0.len());
        }
        for i in (0..self.0.len()).rev() {
            if self.0[i] != o.0[i] {
                return self.0[i].cmp(&o.0[i]);
            }
        }
        Ordering::Equal
    }
    /// Natural logarithm from the three leading limbs.
    fn ln(&self) -> f64 {
        let n = self.0.len();
        if n == 0 {
            return f64::NEG_INFINITY;
        }
        let lo = n.saturating_sub(3);
        let mut v = 0f64;
        for i in (lo..n).rev() {
            v = v * 4294967296.0 + self.0[i] as f64;
        }
        v.ln() + (lo as f64) * 32.0 * std::f64::consts::LN_2
    }
}

// ------------------------------------------------------------------ small helpers

struct Rng(u64);
impl Rng {
    /// splitmix64
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    fn range(&mut self, lo: u32, hi: u32) -> u32 {
        lo + (self.next() % ((hi - lo + 1) as u64)) as u32
    }
}

fn gcd(a: i128, b: i128) -> i128 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}

fn frac(n: i128, d: i128) -> String {
    let g = gcd(n, d);
    if d / g == 1 {
        format!("{}", n / g)
    } else {
        format!("{}/{}", n / g, d / g)
    }
}

// ------------------------------------------------------------------ [1] the winding toy

/// Sum over t in {+1,-1}^sites of prod_e (q + p v_e t_a t_b): the toy density times (2q)^edges
/// when sites = edges (cycles).
fn toy_brute(sites: usize, edges: &[(usize, usize)], v: &[i128], p: i128, q: i128) -> i128 {
    let mut z = 0i128;
    for code in 0u64..(1u64 << sites) {
        let t = |x: usize| -> i128 {
            if (code >> x) & 1 == 0 {
                1
            } else {
                -1
            }
        };
        let mut prod = 1i128;
        for (e, &(a, b)) in edges.iter().enumerate() {
            prod = prod.checked_mul(q + p * v[e] * t(a) * t(b)).expect("overflow");
        }
        z = z.checked_add(prod).expect("overflow");
    }
    z
}

fn cycle(n: usize, offset: usize) -> Vec<(usize, usize)> {
    (0..n).map(|i| (offset + i, offset + (i + 1) % n)).collect()
}

type M2 = [[i128; 2]; 2];

fn m2_mul(a: &M2, b: &M2) -> M2 {
    let mut c = [[0i128; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            c[i][j] = a[i][0]
                .checked_mul(b[0][j])
                .unwrap()
                .checked_add(a[i][1].checked_mul(b[1][j]).unwrap())
                .unwrap();
        }
    }
    c
}

fn part1() {
    println!("[1] Winding toy: site signs of mass 1/2, edge factor 1 + eta V_e t_x t_y on an n-cycle");
    let mut cases = 0usize;
    for (p, q) in [(1i128, 2i128), (1, 3), (2, 5), (3, 4)] {
        for n in 3..=8usize {
            let base = cycle(n, 0);
            let conn = cycle(2 * n, 0);
            let mut triv = cycle(n, 0);
            triv.extend(cycle(n, n));
            for code in 0u32..(1u32 << n) {
                let v: Vec<i128> = (0..n).map(|e| if (code >> e) & 1 == 0 { 1 } else { -1 }).collect();
                let vc: i128 = v.iter().product();
                // lifts of the output: edge i of the 2n-cycle and of the second copy lies over edge i mod n
                let vconn: Vec<i128> = (0..2 * n).map(|i| v[i % n]).collect();
                let a = toy_brute(n, &base, &v, p, q);
                let ac = toy_brute(2 * n, &conn, &vconn, p, q);
                let at = toy_brute(2 * n, &triv, &vconn, p, q);
                // method 2: transfer matrix T_e[a][b] = q + p v_e s_a s_b, s = (+1, -1)
                let mut m: M2 = [[1, 0], [0, 1]];
                for e in 0..n {
                    let t: M2 = [[q + p * v[e], q - p * v[e]], [q - p * v[e], q + p * v[e]]];
                    m = m2_mul(&m, &t);
                }
                let tr = m[0][0] + m[1][1];
                let m2 = m2_mul(&m, &m);
                let tr2 = m2[0][0] + m2[1][1];
                // method 3: closed form, A_n = 2^n (q^n + p^n V_C), A_2n = 4^n (q^2n + p^2n)
                let two_n = 2i128.pow(n as u32);
                let closed = two_n * (q.pow(n as u32) + p.pow(n as u32) * vc);
                let closed_c = two_n * two_n * (q.pow(2 * n as u32) + p.pow(2 * n as u32));
                assert_eq!(a, tr);
                assert_eq!(a, closed);
                assert_eq!(ac, tr2);
                assert_eq!(ac, closed_c);
                assert_eq!(at, a * a, "trivial double cover must give the square");
                // K^2 - K~ = 2 eta^n V_C  <=>  A_n^2 - A_2n = 2 V_C (4pq)^n
                assert_eq!(a * a - ac, 2 * vc * (4 * p * q).pow(n as u32));
                cases += 1;
                if code == 0 && p == 1 && q == 2 && n <= 4 {
                    let s = (2 * q).pow(n as u32);
                    println!(
                        "    eta = 1/2, n = {n}, V = 1: K = {}, K^2 = {}, K~(connected) = {}, K~(trivial) = {}, K^2 - K~ = {}",
                        frac(a, s),
                        frac(a * a, s * s),
                        frac(ac, s * s),
                        frac(at, s * s),
                        frac(a * a - ac, s * s)
                    );
                }
                if p == 1 && q == 2 && n == 3 && vc == -1 && v[0] == -1 && v[1] == 1 {
                    let s = (2 * q).pow(n as u32);
                    println!(
                        "    eta = 1/2, n = 3, V = (-1,1,1): K = {}, K^2 = {}, K~(connected) = {}",
                        frac(a, s),
                        frac(a * a, s * s),
                        frac(ac, s * s)
                    );
                }
            }
        }
    }
    println!(
        "    {cases} cases (eta = 1/2, 1/3, 2/5, 3/4; n = 3..8; every V in {{+1,-1}}^n): brute force = transfer = closed form;"
    );
    println!("    trivial cover gives K^2 exactly; K^2 - K~(connected) = 2 eta^n V_C in every case");
}

// ------------------------------------------------------------------ tag models on tori

/// A t x s torus. Site x = ti * s + si. Edge index d * (t s) + x: d = 0 the time edge x -> x + e_t,
/// d = 1 the space edge x -> x + e_s.
#[derive(Clone, Copy)]
struct Torus {
    t: usize,
    s: usize,
}

impl Torus {
    fn sites(&self) -> usize {
        self.t * self.s
    }
    fn edges(&self) -> Vec<(usize, usize)> {
        let mut e = Vec::new();
        for d in 0..2 {
            for ti in 0..self.t {
                for si in 0..self.s {
                    let x = ti * self.s + si;
                    let y = if d == 0 {
                        ((ti + 1) % self.t) * self.s + si
                    } else {
                        ti * self.s + (si + 1) % self.s
                    };
                    e.push((x, y));
                }
            }
        }
        e
    }
}

/// Integer tag model: site weights m[x][a], edge tables w[e][a * k + b] (tail tag a, head tag b).
#[derive(Clone)]
struct Model {
    k: usize,
    m: Vec<Vec<u32>>,
    w: Vec<Vec<u32>>,
}

fn z_brute(tor: Torus, md: &Model) -> Nat {
    let edges = tor.edges();
    let (n, k) = (tor.sites(), md.k);
    let mut tag = vec![0usize; n];
    let mut z = Nat::zero();
    let total = k.pow(n as u32);
    for code in 0..total {
        let mut c = code;
        for x in 0..n {
            tag[x] = c % k;
            c /= k;
        }
        let mut prod = Nat::one();
        for x in 0..n {
            prod.mul_small(md.m[x][tag[x]]);
        }
        for (e, &(a, b)) in edges.iter().enumerate() {
            prod.mul_small(md.w[e][tag[a] * k + tag[b]]);
        }
        z = z.add(&prod);
    }
    z
}

/// Transfer matrix along the time axis: Z = tr prod_ti T_ti.
fn z_transfer(tor: Torus, md: &Model) -> Nat {
    let (t, s, k) = (tor.t, tor.s, md.k);
    let nst = k.pow(s as u32);
    let ns = tor.sites();
    let digit = |a: usize, i: usize| (a / k.pow(i as u32)) % k;
    let mut acc: Option<Vec<Vec<Nat>>> = None;
    for ti in 0..t {
        let mut tm = vec![vec![Nat::zero(); nst]; nst];
        for a in 0..nst {
            let mut diag = Nat::one();
            for si in 0..s {
                let x = ti * s + si;
                diag.mul_small(md.m[x][digit(a, si)]);
                diag.mul_small(md.w[ns + x][digit(a, si) * k + digit(a, (si + 1) % s)]);
            }
            for b in 0..nst {
                let mut v = diag.clone();
                for si in 0..s {
                    let x = ti * s + si;
                    v.mul_small(md.w[x][digit(a, si) * k + digit(b, si)]);
                }
                tm[a][b] = v;
            }
        }
        acc = Some(match acc {
            None => tm,
            Some(p) => {
                let mut c = vec![vec![Nat::zero(); nst]; nst];
                for i in 0..nst {
                    for l in 0..nst {
                        if p[i][l].is_zero() {
                            continue;
                        }
                        for j in 0..nst {
                            c[i][j] = c[i][j].add(&p[i][l].mul(&tm[l][j]));
                        }
                    }
                }
                c
            }
        });
    }
    let p = acc.unwrap();
    (0..nst).fold(Nat::zero(), |z, i| z.add(&p[i][i]))
}

/// The model pulled back to the (a t) x (b s) cover.
fn lift(tor: Torus, md: &Model, a: usize, b: usize) -> (Torus, Model) {
    let cov = Torus {
        t: a * tor.t,
        s: b * tor.s,
    };
    let proj = |x: usize| ((x / cov.s) % tor.t) * tor.s + (x % cov.s) % tor.s;
    let m = (0..cov.sites()).map(|x| md.m[proj(x)].clone()).collect();
    let mut w = Vec::new();
    for d in 0..2 {
        for x in 0..cov.sites() {
            w.push(md.w[d * tor.sites() + proj(x)].clone());
        }
    }
    (cov, Model { k: md.k, m, w })
}

/// The same model on the transposed torus (time and space exchanged); Z is unchanged.
fn transpose(tor: Torus, md: &Model) -> (Torus, Model) {
    let tr = Torus { t: tor.s, s: tor.t };
    let to_old = |y: usize| (y % tr.s) * tor.s + y / tr.s; // y = si * t + ti  ->  x = ti * s + si
    let m = (0..tr.sites()).map(|y| md.m[to_old(y)].clone()).collect();
    let mut w = Vec::new();
    for d in 0..2 {
        for y in 0..tr.sites() {
            w.push(md.w[(1 - d) * tor.sites() + to_old(y)].clone());
        }
    }
    (tr, Model { k: md.k, m, w })
}

/// Random positive model whose every edge table couples (is not of product form).
fn random_model(tor: Torus, k: usize, rng: &mut Rng) -> Model {
    let m = (0..tor.sites())
        .map(|_| (0..k).map(|_| rng.range(1, 3)).collect())
        .collect();
    let w = (0..2 * tor.sites())
        .map(|_| loop {
            let t: Vec<u32> = (0..k * k).map(|_| rng.range(1, 6)).collect();
            if !table_rank_one(&t, k) {
                break t;
            }
        })
        .collect();
    Model { k, m, w }
}

fn table_rank_one(w: &[u32], k: usize) -> bool {
    for a in 0..k {
        for a2 in 0..k {
            for b in 0..k {
                for b2 in 0..k {
                    if w[a * k + b] as u64 * w[a2 * k + b2] as u64 != w[a * k + b2] as u64 * w[a2 * k + b] as u64 {
                        return false;
                    }
                }
            }
        }
    }
    true
}

// ------------------------------------------------------------------ [2] seam-cut bound

fn part2() {
    println!();
    println!("[2] Seam-cut bound E9.4(i) on random tag models, time double cover (d = 2), F = time edges leaving the last slice");
    let mut rng = Rng(20261206);
    for (tor, k, seeds, brute_cover) in [
        (Torus { t: 3, s: 3 }, 2usize, 8usize, true),
        (Torus { t: 4, s: 3 }, 2, 8, false),
        (Torus { t: 3, s: 3 }, 3, 6, false),
    ] {
        let (mut worst, mut checked) = (0f64, 0usize);
        for _ in 0..seeds {
            // every edge couples, so the whole torus is the coupling graph
            let md = random_model(tor, k, &mut rng);
            let (cov, mdc) = lift(tor, &md, 2, 1);
            let z = z_transfer(tor, &md);
            assert_eq!(z, z_brute(tor, &md), "base: transfer and brute force differ");
            let zc = z_transfer(cov, &mdc);
            if brute_cover {
                assert_eq!(zc, z_brute(cov, &mdc), "cover: transfer and brute force differ");
            }
            // the cover is not trivial on the coupling graph: the identity fails
            assert_ne!(zc, z.pow(2), "a twisted coupling graph gave the identity");
            let seam: Vec<usize> = (0..tor.s).map(|si| (tor.t - 1) * tor.s + si).collect();
            let (mut hi, mut lo) = (Nat::one(), Nat::one());
            let mut log_rho = 0f64;
            for &e in &seam {
                let (h, l) = (*md.w[e].iter().max().unwrap(), *md.w[e].iter().min().unwrap());
                hi.mul_small(h);
                lo.mul_small(l);
                log_rho += (h as f64 / l as f64).ln();
            }
            // rho_F^-2 <= K~/K^2 <= rho_F^2, cross-multiplied in integers
            let z2 = z.pow(2);
            assert!(
                zc.mul(&hi.pow(2)).cmp_nat(&z2.mul(&lo.pow(2))) != Ordering::Less,
                "lower seam bound fails"
            );
            assert!(
                zc.mul(&lo.pow(2)).cmp_nat(&z2.mul(&hi.pow(2))) != Ordering::Greater,
                "upper seam bound fails"
            );
            // proof step: with the seam tables replaced by their minima the identity holds exactly
            let mut cut = md.clone();
            for &e in &seam {
                let l = *md.w[e].iter().min().unwrap();
                cut.w[e] = vec![l; k * k];
            }
            let (_, cutc) = lift(tor, &cut, 2, 1);
            let zcut = z_transfer(tor, &cut);
            assert_eq!(z_transfer(cov, &cutc), zcut.pow(2), "cut model: identity fails");
            // and K' <= K <= K' rho_F (integers: K' lo-scaled), likewise on the cover with rho_F^2
            assert!(zcut.cmp_nat(&z) != Ordering::Greater);
            assert!(z.mul(&lo).cmp_nat(&zcut.mul(&hi)) != Ordering::Greater);
            worst = worst.max((zc.ln() - 2.0 * z.ln()).abs() / (2.0 * log_rho));
            checked += 1;
        }
        println!(
            "    base {}x{}, k = {k}: {checked} models, every edge coupling; K~ != K^2 in all; bound holds in all; cut model gives K~' = K'^2 exactly; max |log(K~/K^2)| / (2 log rho_F) = {worst:.4}{}",
            tor.t,
            tor.s,
            if brute_cover { "; cover also by brute force" } else { "" }
        );
    }
}

// ------------------------------------------------------------------ [3] even winding

fn part3() {
    println!();
    println!("[3] A coupled cycle of homology class (2,1) on the 2 x 5 torus, k = 2");
    let tor = Torus { t: 2, s: 5 };
    let ns = tor.sites();
    let site = |ti: usize, si: usize| ti * tor.s + si;
    // the cycle (0,0) t (1,0) s (1,1) t (0,1) s (0,2) t (1,2) s (1,3) t (0,3) s (0,4) s (0,0)
    let time_edges = [site(0, 0), site(1, 1), site(0, 2), site(1, 3)];
    let space_edges = [site(1, 0), site(0, 1), site(1, 2), site(0, 3), site(0, 4)];
    let cycle_edges: Vec<usize> = time_edges
        .iter()
        .copied()
        .chain(space_edges.iter().map(|&x| ns + x))
        .collect();
    // check that the edges form one closed walk with displacement (2t, s) = (4, 5)
    let edges = tor.edges();
    let mut at = site(0, 0);
    let (mut dt, mut ds) = (0usize, 0usize);
    let order = [
        time_edges[0],
        ns + space_edges[0],
        time_edges[1],
        ns + space_edges[1],
        time_edges[2],
        ns + space_edges[2],
        time_edges[3],
        ns + space_edges[3],
        ns + space_edges[4],
    ];
    for &e in &order {
        assert_eq!(edges[e].0, at);
        at = edges[e].1;
        if e < ns {
            dt += 1
        } else {
            ds += 1
        }
    }
    assert_eq!((at, dt, ds), (site(0, 0), 4, 5));
    let mut rng = Rng(45);
    let (mut held_time, mut failed_space, mut failed_triple, mut tried) = (0, 0, 0, 0);
    for _ in 0..8 {
        let k = 2;
        let m: Vec<Vec<u32>> = (0..ns).map(|_| (0..k).map(|_| rng.range(1, 3)).collect()).collect();
        let mut w: Vec<Vec<u32>> = vec![vec![1; k * k]; 2 * ns];
        for &e in &cycle_edges {
            loop {
                let t: Vec<u32> = (0..k * k).map(|_| rng.range(1, 6)).collect();
                if !table_rank_one(&t, k) {
                    w[e] = t;
                    break;
                }
            }
        }
        let md = Model { k, m, w };
        let z = z_brute(tor, &md);
        assert_eq!(z, z_transfer(tor, &md));
        // time double cover: winding 2 in time is even, the cycle lifts to two closed cycles
        let (ct, mct) = lift(tor, &md, 2, 1);
        let zt = z_brute(ct, &mct);
        assert_eq!(zt, z_transfer(ct, &mct));
        // space double cover: winding 1 in space is odd, the lift is one cycle of length 18
        let (cs, mcs) = lift(tor, &md, 1, 2);
        let zs = z_brute(cs, &mcs);
        let (tcs, tmcs) = transpose(cs, &mcs);
        assert_eq!(zs, z_transfer(tcs, &tmcs));
        // time triple cover: winding 2 is not divisible by 3, the lift is one cycle of length 27
        let (c3, mc3) = lift(tor, &md, 3, 1);
        let z3 = z_transfer(c3, &mc3);
        tried += 1;
        if zt == z.pow(2) {
            held_time += 1;
        }
        if zs != z.pow(2) {
            failed_space += 1;
        }
        if z3 != z.pow(3) {
            failed_triple += 1;
        }
    }
    println!("    {tried} random coupled tables on the 9 cycle edges, all other edges constant:");
    println!("    time double cover (4x5): K~ = K^2 exactly in {held_time}/{tried}");
    println!("    space double cover (2x10): K~ != K^2 in {failed_space}/{tried}");
    println!("    time triple cover (6x5): K~ != K^3 in {failed_triple}/{tried}");
    assert_eq!((held_time, failed_space, failed_triple), (tried, tried, tried));
}

// ------------------------------------------------------------------ [4] cycle bounds, k = 3

type MF = Vec<Vec<f64>>;

fn fmul(a: &MF, b: &MF) -> MF {
    let n = a.len();
    (0..n)
        .map(|i| (0..n).map(|j| (0..n).map(|l| a[i][l] * b[l][j]).sum()).collect())
        .collect()
}

/// Projective (Hilbert) diameter of a positive square matrix: max log of the cross ratios.
fn delta(a: &MF) -> f64 {
    let n = a.len();
    let mut d = 0f64;
    for i in 0..n {
        for j in 0..n {
            for k in 0..n {
                for l in 0..n {
                    d = d.max((a[i][k] * a[j][l] / (a[i][l] * a[j][k])).ln());
                }
            }
        }
    }
    d
}

fn part4() {
    println!();
    println!("[4] Cycle bounds E9.4(ii) on an n-cycle with k tags, connected double cover");
    let mut rng = Rng(7);
    for k in [2usize, 3] {
        let (mut n_inst, mut n_note, mut worst_eig, mut worst_alt) = (0usize, 0usize, f64::INFINITY, 0f64);
        let mut complex_seen = 0usize;
        let mut n_two_tag_fail = 0usize;
        for n in 3..=7usize {
            for inst in 0..300 {
                let masses: Vec<Vec<u32>> = (0..n).map(|_| (0..k).map(|_| rng.range(1, 3)).collect()).collect();
                let tables: Vec<Vec<u32>> = (0..n).map(|_| (0..k * k).map(|_| rng.range(1, 6)).collect()).collect();
                // exact K and K~ by transfer matrices in u128: M = prod_e D_e A_e
                let mut m: Vec<Vec<u128>> = (0..k).map(|i| (0..k).map(|j| (i == j) as u128).collect()).collect();
                for e in 0..n {
                    let mut c = vec![vec![0u128; k]; k];
                    for i in 0..k {
                        for j in 0..k {
                            for l in 0..k {
                                c[i][j] += m[i][l] * masses[e][l] as u128 * tables[e][l * k + j] as u128;
                            }
                        }
                    }
                    m = c;
                }
                let kk: u128 = (0..k).map(|i| m[i][i]).sum();
                let kt: u128 = (0..k).map(|i| (0..k).map(|j| m[i][j] * m[j][i]).sum::<u128>()).sum();
                if k == 2 {
                    // two tags: K^2 - K~ = 2 det M and det M = prod_e det(D_e A_e), which is nonzero
                    // whenever every edge of the cycle couples (is not of product form)
                    let det = m[0][0] as i128 * m[1][1] as i128 - m[0][1] as i128 * m[1][0] as i128;
                    let prod: i128 = (0..n)
                        .map(|e| {
                            let a = |i: usize, j: usize| tables[e][i * 2 + j] as i128;
                            masses[e][0] as i128 * masses[e][1] as i128 * (a(0, 0) * a(1, 1) - a(0, 1) * a(1, 0))
                        })
                        .product();
                    assert_eq!(det, prod);
                    assert_eq!((kk * kk) as i128 - kt as i128, 2 * det);
                    if (0..n).all(|e| !table_rank_one(&tables[e], 2)) {
                        assert_ne!(kk * kk, kt, "two tags, coupled winding cycle, identity holds");
                        n_two_tag_fail += 1;
                    }
                }
                if inst == 0 {
                    // brute force over tags on the n-cycle and the 2n-cycle
                    let base = Torus { t: n, s: 1 };
                    let mut w = tables.clone();
                    w.extend((0..n).map(|_| vec![1u32; k * k])); // the 1-cycle space loops carry weight 1
                    let md = Model {
                        k,
                        m: masses.clone(),
                        w,
                    };
                    assert_eq!(z_brute(base, &md), Nat::from_u128(kk));
                    if n <= 6 {
                        let (cov, mdc) = lift(base, &md, 2, 1);
                        assert_eq!(z_brute(cov, &mdc), Nat::from_u128(kt));
                    }
                }
                let ratio = kt as f64 / (kk as f64 * kk as f64);
                // contraction data of the edge tables
                let mut taus = Vec::new();
                let mut deltas = Vec::new();
                let mut log_rhos = Vec::new();
                for e in 0..n {
                    let a: MF = (0..k)
                        .map(|i| (0..k).map(|j| tables[e][i * k + j] as f64).collect())
                        .collect();
                    let (h, l) = (
                        *tables[e].iter().max().unwrap() as f64,
                        *tables[e].iter().min().unwrap() as f64,
                    );
                    taus.push((h / l - 1.0) / (h / l + 1.0));
                    log_rhos.push((h / l).ln());
                    deltas.push(delta(&a));
                }
                let r: f64 = taus.iter().product();
                let r_birkhoff: f64 = deltas.iter().map(|d| (d / 4.0).tanh()).product();
                // eigenvalues of M (floating point, normalized)
                let scale = m.iter().flatten().copied().max().unwrap() as f64;
                let mf: MF = m
                    .iter()
                    .map(|row| row.iter().map(|&x| x as f64 / scale).collect())
                    .collect();
                let mut v = vec![1f64; k];
                let mut l0 = 0f64;
                for _ in 0..5000 {
                    let w: Vec<f64> = (0..k).map(|i| (0..k).map(|j| mf[i][j] * v[j]).sum()).collect();
                    l0 = w.iter().sum::<f64>() / v.iter().sum::<f64>();
                    let s: f64 = w.iter().sum();
                    v = w.iter().map(|x| x / s).collect();
                }
                let tr: f64 = (0..k).map(|i| mf[i][i]).sum();
                let qmax = if k == 2 {
                    (tr - l0).abs() / l0
                } else {
                    let det = mf[0][0] * (mf[1][1] * mf[2][2] - mf[1][2] * mf[2][1])
                        - mf[0][1] * (mf[1][0] * mf[2][2] - mf[1][2] * mf[2][0])
                        + mf[0][2] * (mf[1][0] * mf[2][1] - mf[1][1] * mf[2][0]);
                    let (sum12, prod12) = (tr - l0, det / l0);
                    let disc = sum12 * sum12 - 4.0 * prod12;
                    if disc >= 0.0 {
                        ((sum12.abs() + disc.sqrt()) / 2.0) / l0
                    } else {
                        complex_seen += 1;
                        prod12.sqrt() / l0
                    }
                };
                // eigenvalue bound |q_i| <= tau(M) <= prod tanh(Delta_e/4) <= r
                assert!(qmax <= r_birkhoff * (1.0 + 1e-9) + 1e-12, "eigenvalue bound fails");
                assert!(r_birkhoff <= r * (1.0 + 1e-12));
                worst_eig = worst_eig.min(r - qmax);
                // the note's bounds: k = 2 with numerator 1 + r^2; general k with (k - 1) r < 1
                let j = (k - 1) as f64;
                if j * r < 1.0 {
                    let lower_num = if k == 2 { 1.0 + r * r } else { 1.0 - j * r * r };
                    let lower = lower_num / ((1.0 + j * r) * (1.0 + j * r));
                    let upper = (1.0 + j * r * r) / ((1.0 - j * r) * (1.0 - j * r));
                    assert!(
                        ratio >= lower * (1.0 - 1e-12) && ratio <= upper * (1.0 + 1e-12),
                        "note's cycle bound fails"
                    );
                    n_note += 1;
                }
                // alternative bound: |log ratio| <= Delta(M) <= min_e 2 log rho_e prod_{f != e} tau_f
                let mfull: MF = {
                    let mut p: MF = (0..k)
                        .map(|i| (0..k).map(|j| (i == j) as u8 as f64).collect())
                        .collect();
                    for e in 0..n {
                        let da: MF = (0..k)
                            .map(|i| {
                                (0..k)
                                    .map(|j| masses[e][i] as f64 * tables[e][i * k + j] as f64)
                                    .collect()
                            })
                            .collect();
                        p = fmul(&p, &da);
                    }
                    p
                };
                let dm = delta(&mfull);
                let alt = (0..n)
                    .map(|e| 2.0 * log_rhos[e] * (0..n).filter(|&f| f != e).map(|f| taus[f]).product::<f64>())
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    ratio.ln().abs() <= dm * (1.0 + 1e-9) + 1e-12,
                    "|log ratio| <= Delta(M) fails"
                );
                assert!(dm <= alt * (1.0 + 1e-9) + 1e-12, "Delta(M) <= alternative bound fails");
                worst_alt = worst_alt.max(ratio.ln().abs() / alt);
                n_inst += 1;
            }
        }
        println!("  k = {k}: {n_inst} random instances (n = 3..7, masses 1..3, tables 1..6); complex subdominant pairs in {complex_seen}");
        println!("    |l_i/l_0| <= prod tanh(Delta(A_e)/4) <= r = prod (rho_e-1)/(rho_e+1) in all; min (r - |q|) = {worst_eig:.3e}");
        if k == 2 {
            println!("    note's bound (1+r^2)/(1+r)^2 <= K~/K^2 <= (1+r^2)/(1-r)^2 holds in all {n_note} instances");
        } else {
            println!("    note's bound (1-2r^2)/(1+2r)^2 <= K~/K^2 <= (1+2r^2)/(1-2r)^2 holds in all {n_note} instances with 2r < 1");
        }
        println!("    |log(K~/K^2)| <= Delta(M) <= min_e 2 log(rho_e) prod_(f!=e) tau_f in all; max ratio to the last bound = {worst_alt:.4}");
        if k == 2 {
            println!("    exact: K^2 - K~ = 2 det M = 2 prod_e det(D_e A_e) in all; K~ != K^2 in all {n_two_tag_fail} instances whose every edge couples");
        }
    }
}

// ------------------------------------------------------------------ [5] the hypothesis is not necessary

fn part5() {
    println!();
    println!("[5] The hypothesis of E9.2 is sufficient, not necessary (k = 3)");
    // (a) one site, a time self-loop with the positive circulant table C = circ(2, 4, 1): the loop
    //     winds once and couples (C has rank 3), yet e_2(C) = 0 gives tr C^2 = (tr C)^2.
    // (b) two sites on the 2 x 1 torus, time edges 0 -> 1 with table A = circ(2,4,1) and 1 -> 0
    //     with B = [[2,2,1],[2,1,1],[1,1,1]]: a coupled 2-cycle winding once in time, and
    //     e_2(A B) = 0 again.
    let a = vec![2u32, 4, 1, 1, 2, 4, 4, 1, 2];
    let b = vec![2u32, 2, 1, 2, 1, 1, 1, 1, 1];
    assert!(!table_rank_one(&a, 3) && !table_rank_one(&b, 3));
    for (name, base, md, k_expected) in [
        (
            "1 x 1 torus, coupled time self-loop circ(2,4,1)",
            Torus { t: 1, s: 1 },
            Model {
                k: 3,
                m: vec![vec![1, 1, 1]],
                w: vec![a.clone(), vec![1; 9]],
            },
            6u64,
        ),
        (
            "2 x 1 torus, coupled time 2-cycle (circ(2,4,1), [[2,2,1],[2,1,1],[1,1,1]])",
            Torus { t: 2, s: 1 },
            Model {
                k: 3,
                m: vec![vec![1, 1, 1]; 2],
                w: vec![a.clone(), b.clone(), vec![1; 9], vec![1; 9]],
            },
            28,
        ),
    ] {
        let z = z_brute(base, &md);
        let (c2, m2) = lift(base, &md, 2, 1);
        let z2 = z_brute(c2, &m2);
        let (c3, m3) = lift(base, &md, 3, 1);
        let z3 = z_brute(c3, &m3);
        println!(
            "    {name}, uniform masses: K = {}, time double cover K~ = {} = K^2, time triple cover K~ = {} != K^3 = {}",
            z.to_u128(),
            z2.to_u128(),
            z3.to_u128(),
            z.pow(3).to_u128()
        );
        assert_eq!(z, Nat::small(k_expected));
        assert_eq!(z2, z.pow(2));
        assert_ne!(z3, z.pow(3));
    }
}

fn main() {
    part1();
    part2();
    part3();
    part4();
    part5();
    println!();
    println!("all checks passed");
}
