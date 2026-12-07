//! YM-R76 (request R-23): electric center sectors of the width-two Z2 slab transfer.
//!
//! Model (YM-R71 Z2 control): spatial L1 x L2 periodic torus, one-step link law (1+us)/2,
//! slice weight 1+v*phi per plaquette, slabs of width two (left slice included, right cut
//! excluded). Marks: electric p_2(x x')-1 per edge, magnetic (1+v phi(x))(1+v phi(y))-1 per
//! face, read along the conditional bridge with middle slice y. Every mark carries the same
//! parameter z. The slab kernel T(z) acts on gauge-invariant functions of the cut links.
//!
//! Two independent evaluations of the traces Tr T(z)^j, sector by sector:
//!   * `dual`:   electric cycle basis, derived in the note:
//!       T_{c,c'} = sum_{S0,S1: d(S0+S1)=c+c'} prod_p m(S0_p,S1_p)
//!                  * [u(1+zu^2)/(1+u^2)]^{|dS1|} (zu^2)^{|c' \ dS1|},
//!       m(0,0)=1, m(1,0)=m(0,1)=zv, m(1,1)=zv^2.
//!   * `primal`: explicit link variables, explicit mid-slice bridge enumeration, explicit gauge
//!       classes, sectors projected with the two center twists.
//! Exact polynomials: modular evaluation at z=0..N-1 for many 61-bit primes, Newton
//! interpolation, Chinese remaindering with an a priori height bound and one extra prime.
//!
//! Modes (output to standard output; timings to standard error):
//!   check L1 L2 jmax nprimes [points]   dual vs primal per sector, plus T(1) = VKVK
//!   poly L1 L2 jmax threads             exact integer polynomials D^j Tr_h T^j
//!   analyze FILE m                      floating root candidates, kappa(1), gcd tests
//!   certify FILE m sector kind re im    exact Rouche certificate of one zero, noncancellation
//!   bounds L1 L2 jmax                   degrees, primes, points and work estimate
use exact_transfer::exact::{ln_ratio, ratio_to_f64};
use num_bigint::{BigInt, BigUint, Sign};
use num_traits::{One, Signed, ToPrimitive, Zero};
use std::time::Instant;

// ---------------------------------------------------------------------------------------------
// Modular arithmetic modulo primes below 2^61.

/// Reduction of any u128 modulo p = 2^61 - c with c < 2^12 (all primes used here), by two
/// folds 2^61 = c (mod p) and one final subtraction.
#[inline]
fn red128(x: u128, p: u64) -> u64 {
    let c = ((1u64 << 61) - p) as u128;
    debug_assert!(c < 4096);
    let mask = (1u128 << 61) - 1;
    let t = (x >> 61) * c + (x & mask);
    let r = ((t >> 61) * c + (t & mask)) as u64;
    if r >= p {
        r - p
    } else {
        r
    }
}
#[inline]
fn mulm(a: u64, b: u64, p: u64) -> u64 {
    red128(a as u128 * b as u128, p)
}
fn addm(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}
fn subm(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}
fn powm(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, a, p);
        }
        a = mulm(a, a, p);
        e >>= 1;
    }
    r
}
fn invm(a: u64, p: u64) -> u64 {
    assert!(a % p != 0, "division by zero mod p");
    powm(a, p - 2, p)
}
/// num/den as an element of F_p (den > 0).
fn fracm(num: i64, den: u64, p: u64) -> u64 {
    let n = if num >= 0 { (num as u64) % p } else { (p - ((-num) as u64) % p) % p };
    mulm(n, invm(den % p, p), p)
}
fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for q in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n % q == 0 {
            return n == q;
        }
    }
    let mut d = n - 1;
    let mut s = 0;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'outer: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powm(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulm(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}
/// The largest `count` primes below 2^61 (2^61-1 first).
fn primes(count: usize) -> Vec<u64> {
    let mut out = Vec::new();
    let mut n = (1u64 << 61) - 1;
    while out.len() < count {
        assert!((1u64 << 61) - n < 4096);
        if is_prime(n) {
            out.push(n);
        }
        n -= 2;
    }
    out
}

/// Dot product of two equal-length slices mod p, with delayed reduction.
fn dotm(a: &[u64], b: &[u64], p: u64) -> u64 {
    let mut s: u64 = 0;
    let mut k = 0;
    let n = a.len();
    while k < n {
        let end = (k + 32).min(n);
        let mut acc: u128 = 0;
        for t in k..end {
            acc += a[t] as u128 * b[t] as u128;
        }
        s = addm(s, red128(acc, p), p);
        k = end;
    }
    s
}
fn matmul(a: &[u64], b: &[u64], n: usize, p: u64) -> Vec<u64> {
    let mut bt = vec![0u64; n * n];
    for i in 0..n {
        for j in 0..n {
            bt[j * n + i] = b[i * n + j];
        }
    }
    let mut c = vec![0u64; n * n];
    for i in 0..n {
        let ar = &a[i * n..(i + 1) * n];
        for j in 0..n {
            c[i * n + j] = dotm(ar, &bt[j * n..(j + 1) * n], p);
        }
    }
    c
}
fn trace(a: &[u64], n: usize, p: u64) -> u64 {
    (0..n).fold(0, |s, i| addm(s, a[i * n + i], p))
}
/// Tr(A^2) = sum_ij A_ij A_ji.
fn trace_sq(a: &[u64], n: usize, p: u64) -> u64 {
    let mut s = 0;
    for i in 0..n {
        for j in 0..n {
            s = addm(s, mulm(a[i * n + j], a[j * n + i], p), p);
        }
    }
    s
}

// ---------------------------------------------------------------------------------------------
// The spatial torus.

struct Torus {
    l1: usize,
    l2: usize,
    ne: usize,
    nf: usize,
    nv: usize,
    face: Vec<u32>,           // edge mask of the boundary of each face
    ends: Vec<(usize, usize)>, // endpoints of each edge
    wx: u32,                   // edges crossing the dual line between columns 0 and 1
    wy: u32,                   // edges crossing the dual line between rows 0 and 1
    lx: u32,                   // a cycle winding once in the first direction
    ly: u32,                   // a cycle winding once in the second direction
}

impl Torus {
    fn new(l1: usize, l2: usize) -> Torus {
        assert!(l1 >= 2 && l2 >= 2);
        let h = |i: usize, j: usize| (j % l2) * l1 + (i % l1);
        let vv = |i: usize, j: usize| l1 * l2 + (j % l2) * l1 + (i % l1);
        let vert = |i: usize, j: usize| (j % l2) * l1 + (i % l1);
        let ne = 2 * l1 * l2;
        let nf = l1 * l2;
        let nv = l1 * l2;
        let mut ends = vec![(0, 0); ne];
        let mut face = vec![0u32; nf];
        let (mut wx, mut wy, mut lx, mut ly) = (0u32, 0u32, 0u32, 0u32);
        for j in 0..l2 {
            for i in 0..l1 {
                ends[h(i, j)] = (vert(i, j), vert(i + 1, j));
                ends[vv(i, j)] = (vert(i, j), vert(i, j + 1));
                face[j * l1 + i] = (1 << h(i, j)) ^ (1 << h(i, j + 1)) ^ (1 << vv(i, j)) ^ (1 << vv(i + 1, j));
            }
        }
        for j in 0..l2 {
            wx |= 1 << h(0, j);
            ly |= 1 << vv(0, j);
        }
        for i in 0..l1 {
            wy |= 1 << vv(i, 0);
            lx |= 1 << h(i, 0);
        }
        let t = Torus { l1, l2, ne, nf, nv, face, ends, wx, wy, lx, ly };
        assert!(t.is_cycle(t.lx) && t.is_cycle(t.ly));
        assert_eq!(t.sector_of(t.lx), 1);
        assert_eq!(t.sector_of(t.ly), 2);
        for f in 0..nf {
            assert!(t.is_cycle(t.face[f]) && t.sector_of(t.face[f]) == 0);
        }
        t
    }
    fn bd(&self, s: u32) -> u32 {
        let mut m = 0;
        for f in 0..self.nf {
            if (s >> f) & 1 == 1 {
                m ^= self.face[f];
            }
        }
        m
    }
    fn is_cycle(&self, c: u32) -> bool {
        let mut deg = vec![0u32; self.nv];
        for e in 0..self.ne {
            if (c >> e) & 1 == 1 {
                deg[self.ends[e].0] ^= 1;
                deg[self.ends[e].1] ^= 1;
            }
        }
        deg.iter().all(|&d| d == 0)
    }
    /// Sector index a + 2b: a = winding parity in the first direction, b in the second.
    fn sector_of(&self, c: u32) -> usize {
        ((c & self.wx).count_ones() as usize & 1) + 2 * ((c & self.wy).count_ones() as usize & 1)
    }
    fn rep(&self, h: usize) -> u32 {
        (if h & 1 == 1 { self.lx } else { 0 }) ^ (if h & 2 == 2 { self.ly } else { 0 })
    }
    /// Gauge orbit mask: edges whose endpoints get different gauge bits.
    fn gauge_mask(&self, g: u32) -> u32 {
        let mut m = 0;
        for e in 0..self.ne {
            let (a, b) = self.ends[e];
            if ((g >> a) ^ (g >> b)) & 1 == 1 {
                m |= 1 << e;
            }
        }
        m
    }
}

fn sector_name(h: usize) -> &'static str {
    ["(0,0)", "(1,0)", "(0,1)", "(1,1)"][h]
}

// ---------------------------------------------------------------------------------------------
// Dual (electric cycle) slab transfer at one point z mod p.

struct Weights {
    u: u64,
    v: u64,
}
fn weights(p: u64) -> Weights {
    Weights { u: fracm(1, 2, p), v: fracm(2, 3, p) }
}

/// Returns the four sector matrices T_h(z), each n x n with n = 2^(nf-1); state S <-> cycle
/// rep(h) + dS, S a subset of the first nf-1 faces.
fn dual_point_dense(t: &Torus, z: u64, p: u64, w: &Weights) -> Vec<Vec<u64>> {
    let nf = t.nf;
    let full = 1usize << nf;
    let n = full >> 1;
    let zv = mulm(z, w.v, p);
    let zv2 = mulm(zv, w.v, p);
    let u2 = mulm(w.u, w.u, p);
    let zu2 = mulm(z, u2, p);
    let alpha = mulm(w.u, invm(addm(1, u2, p), p), p);
    let hb = mulm(alpha, addm(1, zu2, p), p);
    // face weight m(s0, s1)
    let mw = [[1u64, zv], [zv, zv2]];
    // Mprod[F][S1] = prod_p m(F_p xor S1_p, S1_p), built face by face.
    let mut mprod = vec![1u64; full * full];
    for f in 0..full {
        for s1 in 0..full {
            let mut acc = 1u64;
            for q in 0..nf {
                let a = ((f ^ s1) >> q) & 1;
                let b = (s1 >> q) & 1;
                if a | b != 0 {
                    acc = mulm(acc, mw[a][b], p);
                }
            }
            mprod[f * full + s1] = acc;
        }
    }
    let mut mt2 = vec![0u64; n * full];
    for f in 0..n {
        for s1 in 0..full {
            mt2[f * full + s1] = addm(mprod[f * full + s1], mprod[(f ^ (full - 1)) * full + s1], p);
        }
    }
    let mut hbp = vec![1u64; t.ne + 1];
    let mut zp = vec![1u64; t.ne + 1];
    for k in 1..=t.ne {
        hbp[k] = mulm(hbp[k - 1], hb, p);
        zp[k] = mulm(zp[k - 1], zu2, p);
    }
    let bd1: Vec<u32> = (0..full as u32).map(|s| t.bd(s)).collect();
    let mut out = Vec::with_capacity(4);
    for h in 0..4 {
        let rep = t.rep(h);
        // H[S'][S1]
        let mut hm = vec![0u64; n * full];
        for sp in 0..n {
            let cp = rep ^ bd1[sp];
            for s1 in 0..full {
                let b = bd1[s1];
                hm[sp * full + s1] = mulm(hbp[b.count_ones() as usize], zp[(cp & !b).count_ones() as usize], p);
            }
        }
        // G[F][S'] = sum_S1 Mt2[F][S1] H[S'][S1]
        let mut g = vec![0u64; n * n];
        for f in 0..n {
            let row = &mt2[f * full..(f + 1) * full];
            for sp in 0..n {
                g[f * n + sp] = dotm(row, &hm[sp * full..(sp + 1) * full], p);
            }
        }
        let mut tm = vec![0u64; n * n];
        for s in 0..n {
            for sp in 0..n {
                tm[s * n + sp] = g[(s ^ sp) * n + sp];
            }
        }
        out.push(tm);
    }
    out
}

/// Same matrices as `dual_point_dense`, using that prod_p M[F_p][S1_p] is a Kronecker product:
/// for each column S', the vector H[S'][.] is multiplied by the tensor power of M face by face
/// (|F| 2^|F| operations instead of 4^|F|), then the two fillings F and F^c are added.
fn dual_point(t: &Torus, z: u64, p: u64, w: &Weights) -> Vec<Vec<u64>> {
    let nf = t.nf;
    let full = 1usize << nf;
    let n = full >> 1;
    let zv = mulm(z, w.v, p);
    let zv2 = mulm(zv, w.v, p);
    let u2 = mulm(w.u, w.u, p);
    let zu2 = mulm(z, u2, p);
    let alpha = mulm(w.u, invm(addm(1, u2, p), p), p);
    let hb = mulm(alpha, addm(1, zu2, p), p);
    // M[F_p][S1_p]
    let (m00, m01, m10, m11) = (1u64, zv2, zv, zv);
    let mut hbp = vec![1u64; t.ne + 1];
    let mut zp = vec![1u64; t.ne + 1];
    for k in 1..=t.ne {
        hbp[k] = mulm(hbp[k - 1], hb, p);
        zp[k] = mulm(zp[k - 1], zu2, p);
    }
    let bd1: Vec<u32> = (0..full as u32).map(|s| t.bd(s)).collect();
    let bc: Vec<u64> = bd1.iter().map(|b| hbp[b.count_ones() as usize]).collect();
    let mut out = Vec::with_capacity(4);
    let mut y = vec![0u64; full];
    for h in 0..4 {
        let rep = t.rep(h);
        let mut tm = vec![0u64; n * n]; // T[S][S'] = G[S xor S'][S']
        for sp in 0..n {
            let cp = rep ^ bd1[sp];
            for s1 in 0..full {
                y[s1] = mulm(bc[s1], zp[(cp & !bd1[s1]).count_ones() as usize], p);
            }
            for q in 0..nf {
                let bit = 1usize << q;
                for i in 0..full {
                    if i & bit == 0 {
                        let a0 = y[i];
                        let a1 = y[i | bit];
                        y[i] = addm(mulm(m00, a0, p), mulm(m01, a1, p), p);
                        y[i | bit] = addm(mulm(m10, a0, p), mulm(m11, a1, p), p);
                    }
                }
            }
            for f in 0..n {
                tm[(f ^ sp) * n + sp] = addm(y[f], y[f ^ (full - 1)], p);
            }
        }
        out.push(tm);
    }
    out
}

/// Fine transfer at z = 1: V K V K per sector (V: plaquette weights, K: one temporal step).
fn dual_fine_vkvk(t: &Torus, p: u64, w: &Weights) -> Vec<Vec<u64>> {
    let nf = t.nf;
    let n = 1usize << (nf - 1);
    let mut vp = vec![1u64; nf + 1];
    for k in 1..=nf {
        vp[k] = mulm(vp[k - 1], w.v, p);
    }
    let mut out = Vec::new();
    for h in 0..4 {
        let rep = t.rep(h);
        let mut vm = vec![0u64; n * n];
        let mut km = vec![0u64; n * n];
        for s in 0..n {
            for sp in 0..n {
                let k = ((s ^ sp) as u32).count_ones() as usize;
                vm[s * n + sp] = addm(vp[k], vp[nf - k], p);
            }
            let c = rep ^ t.bd(s as u32);
            km[s * n + s] = powm(w.u, c.count_ones() as u64, p);
        }
        let vk = matmul(&vm, &km, n, p);
        out.push(matmul(&vk, &vk, n, p));
    }
    out
}

/// Traces Tr T^j for j in {1,2,4,8} (only up to jmax) for each sector at one point.
fn dual_traces(t: &Torus, z: u64, p: u64, w: &Weights, jmax: usize) -> Vec<[u64; 4]> {
    let n = 1usize << (t.nf - 1);
    let mats = dual_point(t, z, p, w);
    mats.iter()
        .map(|tm| {
            let mut r = [0u64; 4];
            r[0] = trace(tm, n, p);
            r[1] = trace_sq(tm, n, p);
            if jmax >= 4 {
                let t2 = matmul(tm, tm, n, p);
                r[2] = trace_sq(&t2, n, p);
                if jmax >= 8 {
                    let t4 = matmul(&t2, &t2, n, p);
                    r[3] = trace_sq(&t4, n, p);
                }
            }
            r
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// Primal evaluation: link variables, explicit bridges, gauge classes, center twists.

/// Sector traces Tr_h T^j, j in {1,2,4,8}, from the primal slab kernel at one point.
fn primal_traces(t: &Torus, z: u64, p: u64, w: &Weights) -> Vec<[u64; 4]> {
    let ne = t.ne;
    let nconf = 1usize << ne;
    // gauge classes
    let gm: Vec<u32> = (0..(1u32 << t.nv)).map(|g| t.gauge_mask(g)).collect();
    let mut class_min = vec![u32::MAX; nconf];
    for x in 0..nconf as u32 {
        let mut m = x;
        for &g in &gm {
            m = m.min(x ^ g);
        }
        class_min[x as usize] = m;
    }
    let mut reps: Vec<u32> = Vec::new();
    let mut index = vec![usize::MAX; nconf];
    for x in 0..nconf {
        if class_min[x] as usize == x {
            index[x] = reps.len();
            reps.push(x as u32);
        }
    }
    let ncl = reps.len();
    assert_eq!(ncl, 1usize << (t.ne - t.nv + 1));
    let cls = |x: u32| index[class_min[x as usize] as usize];
    // field constants
    let one = 1u64;
    let half = fracm(1, 2, p);
    let qplus = mulm(addm(one, w.u, p), half, p); // probability of a step with s = +1
    let qminus = mulm(subm(one, w.u, p), half, p);
    let q = |s: u32| if s == 0 { qplus } else { qminus }; // s = 0 means +1, 1 means -1
    let sign = |b: u32| if b == 0 { one } else { p - 1 };
    // halves of the edge set for the mid-slice enumeration
    let lo = ne / 2;
    let hi = ne - lo;
    let flux_of = |y: u32| -> u32 {
        let mut f = 0;
        for k in 0..t.nf {
            f |= ((y & t.face[k]).count_ones() & 1) << k;
        }
        f
    };
    let fl_lo: Vec<u32> = (0..(1u32 << lo)).map(|y| flux_of(y)).collect();
    let fl_hi: Vec<u32> = (0..(1u32 << hi)).map(|y| flux_of(y << lo)).collect();
    let inv_haar = invm(powm(2, ne as u64, p), p);
    let mut kmat = vec![0u64; ncl * ncl];
    let mut wtab = vec![0u64; 1 << t.nf];
    let mut blo = vec![0u64; 1 << lo];
    let mut bhi = vec![0u64; 1 << hi];
    let p128 = p as u128;
    for (a, &x) in reps.iter().enumerate() {
        // magnetic weights for every mid-slice flux pattern, at fixed left cut x
        for (fp, wt) in wtab.iter_mut().enumerate() {
            let mut acc = one;
            for k in 0..t.nf {
                let phx = sign((x & t.face[k]).count_ones() & 1);
                let phy = sign(((fp >> k) & 1) as u32);
                let prod = mulm(addm(one, mulm(w.v, phx, p), p), addm(one, mulm(w.v, phy, p), p), p);
                let mark = subm(prod, one, p);
                acc = mulm(acc, addm(one, mulm(z, mark, p), p), p);
            }
            *wt = acc;
        }
        for xp in 0..nconf as u32 {
            // per edge: bridge probabilities of the mid value, and the electric mark
            let mut elec = one;
            let mut br = [[0u64; 2]; 32];
            for e in 0..ne {
                let xe = (x >> e) & 1;
                let xpe = (xp >> e) & 1;
                let path = [mulm(q(xe), q(xpe), p), mulm(q(xe ^ 1), q(1 ^ xpe), p)];
                // path[y]: y=0 (+1): steps s = x*y = x, y*x' = x'; y=1 (-1): steps flipped
                let two_step = addm(path[0], path[1], p); // probability of x -> x' in two steps
                let density = mulm(2, two_step, p); // p_2 relative to Haar
                let mark = subm(density, one, p);
                elec = mulm(elec, addm(one, mulm(z, mark, p), p), p);
                let inv = invm(two_step, p);
                br[e] = [mulm(path[0], inv, p), mulm(path[1], inv, p)];
            }
            for (y, b) in blo.iter_mut().enumerate() {
                let mut acc = one;
                for e in 0..lo {
                    acc = mulm(acc, br[e][(y >> e) & 1], p);
                }
                *b = acc;
            }
            for (y, b) in bhi.iter_mut().enumerate() {
                let mut acc = one;
                for e in 0..hi {
                    acc = mulm(acc, br[lo + e][(y >> e) & 1], p);
                }
                *b = acc;
            }
            let mut total = 0u64;
            for yh in 0..(1usize << hi) {
                let fh = fl_hi[yh];
                let mut s = 0u64;
                let mut acc: u128 = 0;
                for yl in 0..(1usize << lo) {
                    acc += blo[yl] as u128 * wtab[(fl_lo[yl] ^ fh) as usize] as u128;
                    if yl & 31 == 31 {
                        s = addm(s, (acc % p128) as u64, p);
                        acc = 0;
                    }
                }
                s = addm(s, (acc % p128) as u64, p);
                total = addm(total, mulm(s, bhi[yh], p), p);
            }
            let kern = mulm(elec, total, p);
            let b = cls(xp);
            kmat[a * ncl + b] = addm(kmat[a * ncl + b], mulm(kern, inv_haar, p), p);
        }
    }
    // twisted traces Tr(K^j R), R in {1, Rx, Ry, RxRy}
    let k2 = matmul(&kmat, &kmat, ncl, p);
    let k4 = matmul(&k2, &k2, ncl, p);
    let k8 = matmul(&k4, &k4, ncl, p);
    let pw = [&kmat, &k2, &k4, &k8];
    let twist_masks = [0u32, t.wx, t.wy, t.wx ^ t.wy];
    let mut tw = [[0u64; 4]; 4]; // [twist][j]
    for (ti, &m) in twist_masks.iter().enumerate() {
        for (ji, mat) in pw.iter().enumerate() {
            let mut s = 0;
            for (b, &xb) in reps.iter().enumerate() {
                s = addm(s, mat[b * ncl + cls(xb ^ m)], p);
            }
            tw[ti][ji] = s;
        }
    }
    let quarter = fracm(1, 4, p);
    let mut out = vec![[0u64; 4]; 4];
    for h in 0..4 {
        let (ah, bh) = (h & 1, (h >> 1) & 1);
        for ji in 0..4 {
            let mut s = 0;
            for ti in 0..4 {
                let (st, tt) = (ti & 1, (ti >> 1) & 1);
                let val = tw[ti][ji];
                s = if (ah * st + bh * tt) & 1 == 1 { subm(s, val, p) } else { addm(s, val, p) };
            }
            out[h][ji] = mulm(s, quarter, p);
        }
    }
    out
}

// ---------------------------------------------------------------------------------------------
// Interpolation and Chinese remaindering.

/// Monomial coefficients mod p of the polynomial of degree < n with values ys at z = 0..n-1.
fn interpolate(ys: &[u64], p: u64) -> Vec<u64> {
    let n = ys.len();
    let mut c = ys.to_vec();
    for j in 1..n {
        let inv = invm(j as u64, p);
        for i in (j..n).rev() {
            c[i] = mulm(subm(c[i], c[i - 1], p), inv, p);
        }
    }
    let mut poly = vec![0u64; n];
    poly[0] = c[n - 1];
    let mut deg = 0;
    for k in (0..n - 1).rev() {
        // poly = poly * (z - k) + c[k]
        let mut next = vec![0u64; n];
        for i in 0..=deg {
            next[i + 1] = addm(next[i + 1], poly[i], p);
            next[i] = subm(next[i], mulm(poly[i], k as u64 % p, p), p);
        }
        next[0] = addm(next[0], c[k], p);
        poly = next;
        deg += 1;
    }
    poly
}

/// Garner reconstruction in [0, prod p).
fn crt(res: &[u64], ps: &[u64]) -> BigUint {
    let mut x = BigUint::from(res[0]);
    let mut m = BigUint::from(ps[0]);
    for i in 1..ps.len() {
        let p = ps[i];
        let xm = (&x % p).to_u64().unwrap();
        let mm = (&m % p).to_u64().unwrap();
        let tt = mulm(subm(res[i] % p, xm, p), invm(mm, p), p);
        x += &m * tt;
        m *= p;
    }
    x
}

// ---------------------------------------------------------------------------------------------
// Integer scaling for u = 1/2, v = 2/3: D = 9^nf 20^ne makes D*T an integer polynomial matrix
// with nonnegative coefficients; the coefficients of D^j Tr T^j sum to D^j Z_j(1) <= 25^{(ne+nf)j}.

fn scale_d(t: &Torus) -> BigUint {
    BigUint::from(9u32).pow(t.nf as u32) * BigUint::from(20u32).pow(t.ne as u32)
}
fn height_bound(t: &Torus, j: usize) -> BigUint {
    BigUint::from(25u32).pow(((t.ne + t.nf) * j) as u32)
}
const JS: [usize; 4] = [1, 2, 4, 8];

struct Plan {
    points: usize,
    nprimes: usize,
}
fn plan(t: &Torus, jmax: usize) -> Plan {
    let points = (t.ne + t.nf) * jmax + 1;
    let bound = height_bound(t, jmax);
    let ps = primes(64);
    let mut m = BigUint::one();
    let mut k = 0;
    while m <= bound {
        m *= ps[k];
        k += 1;
    }
    Plan { points, nprimes: k + 1 } // one extra prime as a consistency check
}

/// Evaluate the dual traces at every (prime, point), in parallel.
fn eval_all(t: &Torus, ps: &[u64], points: usize, jmax: usize, threads: usize) -> Vec<Vec<Vec<[u64; 4]>>> {
    // result[prime][point][sector]
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Mutex;
    let total = ps.len() * points;
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Vec<Vec<[u64; 4]>>>> = Mutex::new(vec![vec![Vec::new(); points]; ps.len()]);
    let start = Instant::now();
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let k = next.fetch_add(1, Ordering::SeqCst);
                if k >= total {
                    break;
                }
                let (pi, zi) = (k / points, k % points);
                let p = ps[pi];
                let w = weights(p);
                let r = dual_traces(t, zi as u64, p, &w, jmax);
                out.lock().unwrap()[pi][zi] = r;
                if (k + 1) % 200 == 0 {
                    eprintln!("  {} of {} evaluations, {:.1} s", k + 1, total, start.elapsed().as_secs_f64());
                }
            });
        }
    });
    out.into_inner().unwrap()
}

/// Dual traces at one point z for every prime, primes distributed over threads.
fn eval_one(t: &Torus, ps: &[u64], z: u64, jmax: usize, threads: usize) -> Vec<Vec<[u64; 4]>> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Mutex;
    let next = AtomicUsize::new(0);
    let out: Mutex<Vec<Vec<[u64; 4]>>> = Mutex::new(vec![Vec::new(); ps.len()]);
    std::thread::scope(|sc| {
        for _ in 0..threads {
            sc.spawn(|| loop {
                let k = next.fetch_add(1, Ordering::SeqCst);
                if k >= ps.len() {
                    break;
                }
                let w = weights(ps[k]);
                let r = dual_traces(t, z, ps[k], &w, jmax);
                out.lock().unwrap()[k] = r;
            });
        }
    });
    out.into_inner().unwrap()
}

/// Integer polynomials N_{h,j} = D^j Tr_h T^j, indexed [sector][j index].
fn exact_polys(t: &Torus, jmax: usize, threads: usize) -> Vec<Vec<Vec<BigUint>>> {
    let pl = plan(t, jmax);
    let ps = primes(pl.nprimes);
    eprintln!("torus {}x{}: {} points, {} primes", t.l1, t.l2, pl.points, ps.len());
    let vals = eval_all(t, &ps, pl.points, jmax, threads);
    let d = scale_d(t);
    let mut result = vec![vec![Vec::new(); 4]; 4];
    for (ji, &j) in JS.iter().enumerate() {
        if j > jmax {
            continue;
        }
        let deg = (t.ne + t.nf) * j;
        let bound = height_bound(t, j);
        let dj = d.pow(j as u32);
        for h in 0..4 {
            // residues of D^j Tr_h T^j at each prime, as polynomials
            let mut coeffs_mod: Vec<Vec<u64>> = Vec::new();
            for (pi, &p) in ps.iter().enumerate() {
                let djm = (&dj % p).to_u64().unwrap();
                let ys: Vec<u64> = (0..=deg).map(|zi| mulm(vals[pi][zi][h][ji], djm, p)).collect();
                coeffs_mod.push(interpolate(&ys, p));
            }
            // reconstruct with all but the last prime, check with the last one
            let k = ps.len() - 1;
            let mut poly = Vec::with_capacity(deg + 1);
            for c in 0..=deg {
                let res: Vec<u64> = (0..k).map(|pi| coeffs_mod[pi][c]).collect();
                let x = crt(&res, &ps[..k]);
                assert!(x <= bound, "coefficient above the a priori bound");
                assert_eq!((&x % ps[k]).to_u64().unwrap(), coeffs_mod[k][c], "check prime disagrees");
                poly.push(x);
            }
            let sum: BigUint = poly.iter().sum();
            assert!(sum <= bound, "coefficient sum above the a priori bound");
            result[h][ji] = poly;
        }
    }
    result
}

// ---------------------------------------------------------------------------------------------
// Floating roots (candidates only): Aberth-Ehrlich with Newton-polygon starting points.

#[derive(Clone, Copy, Debug)]
struct Cx {
    re: f64,
    im: f64,
}
impl Cx {
    fn new(re: f64, im: f64) -> Cx {
        Cx { re, im }
    }
    fn add(self, o: Cx) -> Cx {
        Cx::new(self.re + o.re, self.im + o.im)
    }
    fn sub(self, o: Cx) -> Cx {
        Cx::new(self.re - o.re, self.im - o.im)
    }
    fn mul(self, o: Cx) -> Cx {
        Cx::new(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)
    }
    fn div(self, o: Cx) -> Cx {
        let d = o.re * o.re + o.im * o.im;
        Cx::new((self.re * o.re + self.im * o.im) / d, (self.im * o.re - self.re * o.im) / d)
    }
    fn abs(self) -> f64 {
        self.re.hypot(self.im)
    }
    fn scale(self, s: f64) -> Cx {
        Cx::new(self.re * s, self.im * s)
    }
}

/// The sector matrices T_h(z) in complex double precision, by the same Kronecker build as
/// `dual_point`. Every operation is + or x on values whose absolute-value images are the same
/// program at |z| (all weights are positive), so the forward error of any output is at most
/// ((1+eps)^K - 1) times its value at |z|, eps = 2.83 * 2^-53, K = the operation depth.
fn dual_point_c(t: &Torus, z: Cx) -> Vec<Vec<Cx>> {
    let nf = t.nf;
    let full = 1usize << nf;
    let n = full >> 1;
    let (u, v) = (0.5f64, 2.0f64 / 3.0);
    let zv = z.scale(v);
    let zv2 = zv.scale(v);
    let zu2 = z.scale(u * u);
    let alpha = u / (1.0 + u * u);
    let hb = Cx::new(1.0, 0.0).add(zu2).scale(alpha);
    let (m00, m01, m10, m11) = (Cx::new(1.0, 0.0), zv2, zv, zv);
    let mut hbp = vec![Cx::new(1.0, 0.0); t.ne + 1];
    let mut zp = vec![Cx::new(1.0, 0.0); t.ne + 1];
    for k in 1..=t.ne {
        hbp[k] = hbp[k - 1].mul(hb);
        zp[k] = zp[k - 1].mul(zu2);
    }
    let bd1: Vec<u32> = (0..full as u32).map(|s| t.bd(s)).collect();
    let mut out = Vec::with_capacity(4);
    let mut y = vec![Cx::new(0.0, 0.0); full];
    for h in 0..4 {
        let rep = t.rep(h);
        let mut tm = vec![Cx::new(0.0, 0.0); n * n];
        for sp in 0..n {
            let cp = rep ^ bd1[sp];
            for s1 in 0..full {
                y[s1] = hbp[bd1[s1].count_ones() as usize].mul(zp[(cp & !bd1[s1]).count_ones() as usize]);
            }
            for q in 0..nf {
                let bit = 1usize << q;
                for i in 0..full {
                    if i & bit == 0 {
                        let (a0, a1) = (y[i], y[i | bit]);
                        y[i] = m00.mul(a0).add(m01.mul(a1));
                        y[i | bit] = m10.mul(a0).add(m11.mul(a1));
                    }
                }
            }
            for f in 0..n {
                tm[(f ^ sp) * n + sp] = y[f].add(y[f ^ (full - 1)]);
            }
        }
        out.push(tm);
    }
    out
}
fn matmul_c(a: &[Cx], b: &[Cx], n: usize) -> Vec<Cx> {
    let mut bt = vec![Cx::new(0.0, 0.0); n * n];
    for i in 0..n {
        for j in 0..n {
            bt[j * n + i] = b[i * n + j];
        }
    }
    let mut c = vec![Cx::new(0.0, 0.0); n * n];
    for i in 0..n {
        for j in 0..n {
            let (mut re, mut im) = (0.0f64, 0.0f64);
            for k in 0..n {
                let (x, y) = (a[i * n + k], bt[j * n + k]);
                re += x.re * y.re - x.im * y.im;
                im += x.re * y.im + x.im * y.re;
            }
            c[i * n + j] = Cx::new(re, im);
        }
    }
    c
}
fn trace_sq_c(a: &[Cx], n: usize) -> Cx {
    let mut s = Cx::new(0.0, 0.0);
    for i in 0..n {
        for j in 0..n {
            s = s.add(a[i * n + j].mul(a[j * n + i]));
        }
    }
    s
}

/// Newton correction p(z)/p'(z), evaluated on the reversed polynomial when |z| > 1.
fn newton_ratio(a: &[f64], z: Cx) -> Cx {
    let n = a.len() - 1;
    if z.abs() <= 1.0 {
        let mut pv = Cx::new(a[n], 0.0);
        let mut dv = Cx::new(0.0, 0.0);
        for k in (0..n).rev() {
            dv = dv.mul(z).add(pv);
            pv = pv.mul(z).add(Cx::new(a[k], 0.0));
        }
        pv.div(dv)
    } else {
        let wv = Cx::new(1.0, 0.0).div(z);
        // q(w) = sum_k a_{n-k} w^k
        let mut qv = Cx::new(a[0], 0.0);
        let mut dq = Cx::new(0.0, 0.0);
        for k in 1..=n {
            dq = dq.mul(wv).add(qv);
            qv = qv.mul(wv).add(Cx::new(a[k], 0.0));
        }
        // p'/p = n/z - w^2 q'(w)/q(w)
        let lp = Cx::new(n as f64, 0.0).mul(wv).sub(wv.mul(wv).mul(dq.div(qv)));
        Cx::new(1.0, 0.0).div(lp)
    }
}

fn aberth(a: &[f64]) -> (Vec<Cx>, usize, f64) {
    let n = a.len() - 1;
    assert!(a[0] != 0.0 && a[n] != 0.0);
    // Newton polygon: upper convex hull of (k, log|a_k|)
    let pts: Vec<(f64, f64)> = a.iter().enumerate().map(|(k, &c)| (k as f64, c.abs().ln())).collect();
    let mut hull: Vec<usize> = Vec::new();
    for k in 0..=n {
        if a[k] == 0.0 {
            continue;
        }
        while hull.len() >= 2 {
            let (i, j) = (hull[hull.len() - 2], hull[hull.len() - 1]);
            let cross = (pts[j].0 - pts[i].0) * (pts[k].1 - pts[i].1) - (pts[j].1 - pts[i].1) * (pts[k].0 - pts[i].0);
            if cross >= 0.0 {
                hull.pop();
            } else {
                break;
            }
        }
        hull.push(k);
    }
    let mut z = Vec::with_capacity(n);
    for s in 0..hull.len() - 1 {
        let (i, j) = (hull[s], hull[s + 1]);
        let m = j - i;
        let r = ((pts[i].1 - pts[j].1) / m as f64).exp();
        for k in 0..m {
            let ang = 2.0 * std::f64::consts::PI * (k as f64) / (m as f64) + 0.7 + 0.3 * s as f64;
            z.push(Cx::new(r * ang.cos(), r * ang.sin()));
        }
    }
    let mut iters = 0;
    let mut maxcorr = f64::INFINITY;
    let mut done = vec![false; n];
    for it in 0..5000 {
        iters = it + 1;
        maxcorr = 0.0;
        for k in 0..n {
            if done[k] {
                continue;
            }
            let nr = newton_ratio(a, z[k]);
            let mut s = Cx::new(0.0, 0.0);
            for j in 0..n {
                if j != k {
                    s = s.add(Cx::new(1.0, 0.0).div(z[k].sub(z[j])));
                }
            }
            let corr = nr.div(Cx::new(1.0, 0.0).sub(nr.mul(s)));
            if !(corr.re.is_finite() && corr.im.is_finite()) {
                // coincident estimates or overflow: nudge this estimate and retry
                let r = z[k].abs().max(1e-3);
                z[k] = z[k].add(Cx::new(1e-3 * r * (1.0 + k as f64 % 7.0), 1e-3 * r * (2.0 + k as f64 % 5.0)));
                maxcorr = f64::INFINITY;
                continue;
            }
            z[k] = z[k].sub(corr);
            let rel = corr.abs() / z[k].abs().max(1e-300);
            if rel < 1e-16 {
                done[k] = true;
            }
            maxcorr = maxcorr.max(rel);
        }
        if maxcorr < 1e-15 {
            break;
        }
    }
    (z, iters, maxcorr)
}

fn dist_segment(z: Cx) -> f64 {
    if z.re < 0.0 {
        z.abs()
    } else if z.re > 1.0 {
        z.sub(Cx::new(1.0, 0.0)).abs()
    } else {
        z.im.abs()
    }
}

// ---------------------------------------------------------------------------------------------
// Polynomial files.

/// Lines: "torus L1 L2", "scale D", "poly h j c0 c1 ... cn" (h = 0..3 sectors, 4 = physical sum).
fn write_polys(t: &Torus, polys: &[Vec<Vec<BigUint>>], jmax: usize) -> String {
    let mut s = format!("torus {} {}\nscale {}\n", t.l1, t.l2, scale_d(t));
    for (ji, &j) in JS.iter().enumerate() {
        if j > jmax {
            continue;
        }
        let mut phys = vec![BigUint::zero(); polys[0][ji].len()];
        for h in 0..4 {
            s += &format!("poly {} {}", h, j);
            for (k, c) in polys[h][ji].iter().enumerate() {
                s += &format!(" {}", c);
                phys[k] += c;
            }
            s += "\n";
        }
        s += &format!("poly 4 {}", j);
        for c in &phys {
            s += &format!(" {}", c);
        }
        s += "\n";
    }
    s
}

struct PolyFile {
    l1: usize,
    l2: usize,
    d: BigInt,
    polys: Vec<(usize, usize, Vec<BigInt>)>,
}
fn read_polys(path: &str) -> PolyFile {
    let text = std::fs::read_to_string(path).expect("read polynomial file");
    let mut pf = PolyFile { l1: 0, l2: 0, d: BigInt::one(), polys: Vec::new() };
    for line in text.lines() {
        let f: Vec<&str> = line.split_whitespace().collect();
        match f.first() {
            Some(&"torus") => {
                pf.l1 = f[1].parse().unwrap();
                pf.l2 = f[2].parse().unwrap();
            }
            Some(&"scale") => pf.d = f[1].parse().unwrap(),
            Some(&"poly") => {
                let h = f[1].parse().unwrap();
                let j = f[2].parse().unwrap();
                let c = f[3..].iter().map(|x| x.parse::<BigInt>().unwrap()).collect();
                pf.polys.push((h, j, c));
            }
            _ => {}
        }
    }
    pf
}
impl PolyFile {
    fn get(&self, h: usize, j: usize) -> &Vec<BigInt> {
        &self.polys.iter().find(|(a, b, _)| *a == h && *b == j).expect("polynomial missing").2
    }
}

fn trim(c: &[BigInt]) -> (usize, Vec<BigInt>) {
    // strip the zero at the origin and trailing zeros; returns (origin order, stripped)
    let lo = c.iter().position(|x| !x.is_zero()).unwrap();
    let hi = c.iter().rposition(|x| !x.is_zero()).unwrap();
    (lo, c[lo..=hi].to_vec())
}

/// gcd degree mod a prime of two integer polynomials (after stripping origin zeros).
fn gcd_degree_mod(a: &[BigInt], b: &[BigInt], p: u64) -> usize {
    let red = |c: &[BigInt]| -> Vec<u64> {
        c.iter()
            .map(|x| {
                let r = x % BigInt::from(p);
                let r = if r.is_negative() { r + BigInt::from(p) } else { r };
                r.to_u64().unwrap()
            })
            .collect()
    };
    let norm = |mut v: Vec<u64>| -> Vec<u64> {
        while v.len() > 1 && *v.last().unwrap() == 0 {
            v.pop();
        }
        v
    };
    let mut x = norm(red(a));
    let mut y = norm(red(b));
    assert!(*x.last().unwrap() != 0 && *y.last().unwrap() != 0, "prime divides a leading coefficient");
    while !(y.len() == 1 && y[0] == 0) {
        // x mod y
        let inv = invm(*y.last().unwrap(), p);
        while x.len() >= y.len() && !(x.len() == 1 && x[0] == 0) {
            let shift = x.len() - y.len();
            let f = mulm(*x.last().unwrap(), inv, p);
            for i in 0..y.len() {
                x[shift + i] = subm(x[shift + i], mulm(f, y[i], p), p);
            }
            x.pop();
            x = norm(x);
            if x.is_empty() {
                x = vec![0];
            }
        }
        std::mem::swap(&mut x, &mut y);
    }
    x.len() - 1
}

// ---------------------------------------------------------------------------------------------
// Exact certificates with Gaussian dyadic numbers (X + iY) / 2^s.

/// 2^{s n} p(c) for c = (x + i y)/2^s, integer coefficients; returns (re, im).
fn eval_scaled(a: &[BigInt], x: &BigInt, y: &BigInt, s: u64) -> (BigInt, BigInt) {
    let n = a.len() - 1;
    let (mut re, mut im) = (a[n].clone(), BigInt::zero());
    for k in (0..n).rev() {
        let nre = &re * x - &im * y;
        let nim = &re * y + &im * x;
        re = nre + (&a[k] << (s * (n - k) as u64));
        im = nim;
    }
    (re, im)
}
fn deriv(a: &[BigInt]) -> Vec<BigInt> {
    (1..a.len()).map(|k| &a[k] * BigInt::from(k)).collect()
}
fn isqrt_floor(v: &BigInt) -> BigInt {
    BigInt::from_biguint(Sign::Plus, v.to_biguint().unwrap().sqrt())
}
fn isqrt_ceil(v: &BigInt) -> BigInt {
    let f = isqrt_floor(v);
    if &(&f * &f) == v {
        f
    } else {
        f + 1
    }
}
fn dec(x: &BigInt, s: u64, digits: usize) -> String {
    // decimal of x / 2^s
    let neg = x.is_negative();
    let ax = x.abs();
    let scaled = (&ax * BigInt::from(10u32).pow(digits as u32)) >> s;
    let st = format!("{:0>width$}", scaled, width = digits + 1);
    let (ip, fp) = st.split_at(st.len() - digits);
    format!("{}{}.{}", if neg { "-" } else { "" }, ip, fp)
}

struct Cert {
    x: BigInt,
    y: BigInt,
    s: u64,
    rbits: u64,
    ok: bool,
    detail: String,
}

/// Polish c by exact Newton steps, then check Rouche on |z - c| < r = 2^-rbits:
///   |p(c)| + (r^2/2) p''(rho + r) < r |p'(c)|,  rho >= |c|,
/// valid because p has nonnegative coefficients (|q_k| <= p^(k)(rho)/k! for the Taylor
/// coefficients q_k at c). Then exactly one zero of p lies in the open disk.
fn certify_zero(a: &[BigInt], c0: Cx, s: u64, rbits: u64) -> Cert {
    assert!(a.iter().all(|x| !x.is_negative()));
    let n = a.len() - 1;
    let da = deriv(a);
    let dda = deriv(&da);
    let to_fix = |v: f64| BigInt::from((v * (1u64 << 52) as f64).round() as i64) << (s - 52);
    let mut x = to_fix(c0.re);
    let mut y = to_fix(c0.im);
    for _ in 0..12 {
        let (pr, pi) = eval_scaled(a, &x, &y, s); // 2^{sn} p
        let (dr, di) = eval_scaled(&da, &x, &y, s); // 2^{s(n-1)} p'
        // p/p' = 2^{-s} (pr + i pi)/(dr + i di)
        let den = &dr * &dr + &di * &di;
        if den.is_zero() {
            break;
        }
        let nre = &pr * &dr + &pi * &di;
        let nim = &pi * &dr - &pr * &di;
        // correction in units of 2^-s: (p/p') * 2^s = (nre + i nim)/den
        let cre = &nre / &den;
        let cim = &nim / &den;
        x -= &cre;
        y -= &cim;
        if cre.abs() <= BigInt::one() && cim.abs() <= BigInt::one() {
            break;
        }
    }
    // magnitudes
    let (pr, pi) = eval_scaled(a, &x, &y, s);
    let (dr, di) = eval_scaled(&da, &x, &y, s);
    let pabs_ub = isqrt_ceil(&(&pr * &pr + &pi * &pi)); // >= 2^{sn}|p(c)|
    let dabs_lb = isqrt_floor(&(&dr * &dr + &di * &di)); // <= 2^{s(n-1)}|p'(c)|
    let rho = isqrt_ceil(&(&x * &x + &y * &y)) + BigInt::one(); // 2^s rho >= 2^s |c|
    // rho + r in units 2^-s (s > rbits)
    let rr = BigInt::one() << (s - rbits);
    let (ppr, _) = eval_scaled(&dda, &(&rho + &rr), &BigInt::zero(), s); // 2^{s(n-2)} p''(rho+r)
    // Compare in units 2^{-sn}:  pabs_ub + (r^2/2) ppr 2^{2s} < r dabs_lb 2^s,
    // with r = 2^-rbits: multiply by 2^{2 rbits + 1}.
    let lhs = (&pabs_ub << (2 * rbits + 1)) + (&ppr << (2 * s));
    let rhs = &dabs_lb << (s + rbits + 1);
    let ok = lhs < rhs;
    let detail = format!(
        "deg {} log2|p(c)| {:.1} log2|p'(c)| {:.1} log2 p''(rho+r) {:.1} (scaled units)",
        n,
        pabs_ub.bits() as f64 - (s * n as u64) as f64,
        dabs_lb.bits() as f64 - (s * (n as u64 - 1)) as f64,
        ppr.bits() as f64 - (s * (n as u64 - 2)) as f64
    );
    Cert { x, y, s, rbits, ok, detail }
}

/// Check |q(z)| > 0 on |z - c| <= r: |q(c)| > r q'(rho + r) (q with nonnegative coefficients).
fn certify_nonzero(b: &[BigInt], cert: &Cert) -> (bool, f64) {
    assert!(b.iter().all(|x| !x.is_negative()));
    let n = b.len() - 1;
    let s = cert.s;
    let db = deriv(b);
    let (qr, qi) = eval_scaled(b, &cert.x, &cert.y, s);
    let qabs_lb = isqrt_floor(&(&qr * &qr + &qi * &qi)); // <= 2^{sn}|q(c)|
    let rho = isqrt_ceil(&(&cert.x * &cert.x + &cert.y * &cert.y)) + BigInt::one();
    let rr = BigInt::one() << (s - cert.rbits);
    let (dq, _) = eval_scaled(&db, &(&rho + &rr), &BigInt::zero(), s); // 2^{s(n-1)} q'(rho+r)
    // compare 2^{sn}|q(c)| > 2^{-rbits} 2^s dq
    let ok = (&qabs_lb << cert.rbits) > (&dq << s);
    let log2q = qabs_lb.bits() as f64 - (s * n as u64) as f64;
    (ok, log2q)
}

// ---------------------------------------------------------------------------------------------

/// round(v 2^s) exactly, for any finite double.
fn fixed(v: f64, s: u64) -> BigInt {
    if v == 0.0 {
        return BigInt::zero();
    }
    let bits = v.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i64;
    let frac = bits & ((1u64 << 52) - 1);
    let mant = if exp == 0 { frac << 1 } else { frac | (1u64 << 52) };
    let e = exp - 1075; // |v| = mant 2^e
    let shift = e + s as i64;
    let mag = if shift >= 0 {
        BigInt::from(mant) << shift as u64
    } else {
        let sh = (-shift) as u64;
        (BigInt::from(mant) + (BigInt::one() << (sh - 1))) >> sh
    };
    if bits >> 63 == 1 {
        -mag
    } else {
        mag
    }
}

/// Lower bound, in units 2^-s, of the distance of (x + i y) 2^-s to the segment [0,1].
fn dist_seg_lb(x: &BigInt, y: &BigInt, s: u64) -> BigInt {
    let one = BigInt::one() << s;
    if x.is_negative() {
        isqrt_floor(&(x * x + y * y))
    } else if x > &one {
        let dx = x - &one;
        isqrt_floor(&(&dx * &dx + y * y))
    } else {
        y.abs()
    }
}

struct Enclosure {
    centers: Vec<(BigInt, BigInt)>, // z_i 2^s
    radii: Vec<BigInt>,             // upper bounds of n |w_i|, units 2^-s
    s: u64,
}

/// Gerschgorin enclosure of all zeros (Braess-Hadeler form): with distinct approximations z_i
/// and Weierstrass corrections w_i = p(z_i) / (a_n prod_{j != i} (z_i - z_j)), the zeros of p
/// are the eigenvalues of diag(z) - w 1^T, hence lie in the union of the disks
/// |z - z_i| <= n |w_i|, and a union of k of these disks disjoint from the others holds
/// exactly k zeros. All quantities below are exact (dyadic z_i, integer coefficients).
fn enclose(a: &[BigInt], roots: &[Cx], s: u64, refine: usize) -> Enclosure {
    let n = a.len() - 1;
    assert_eq!(roots.len(), n);
    let mut centers: Vec<(BigInt, BigInt)> = roots.iter().map(|r| (fixed(r.re, s), fixed(r.im, s))).collect();
    let lead = &a[n];
    // exact Weierstrass corrections: 2^s w_i = P conj(G) / (a_n |G|^2), returned as (re, im, den)
    let corrections = |centers: &Vec<(BigInt, BigInt)>| -> Vec<(BigInt, BigInt, BigInt)> {
        (0..n)
            .map(|i| {
                let (xi, yi) = &centers[i];
                let (pr, pi) = eval_scaled(a, xi, yi, s); // 2^{sn} p(z_i)
                let (mut gr, mut gi) = (BigInt::one(), BigInt::zero()); // 2^{s(n-1)} prod (z_i - z_j)
                for j in 0..n {
                    if j == i {
                        continue;
                    }
                    let dr = xi - &centers[j].0;
                    let di = yi - &centers[j].1;
                    let nr = &gr * &dr - &gi * &di;
                    let ni = &gr * &di + &gi * &dr;
                    gr = nr;
                    gi = ni;
                }
                let gg = &gr * &gr + &gi * &gi;
                assert!(!gg.is_zero(), "coincident approximations");
                (&pr * &gr + &pi * &gi, &pi * &gr - &pr * &gi, lead * gg)
            })
            .collect()
    };
    // a few exact Weierstrass (Durand-Kerner) steps sharpen the double-precision roots
    // stop once every correction is below 2^(40-s); `refine` caps the number of steps
    for _ in 0..refine {
        let c = corrections(&centers);
        let mut small = true;
        let tol = BigInt::one() << 40u32;
        for i in 0..n {
            let dx = &c[i].0 / &c[i].2;
            let dy = &c[i].1 / &c[i].2;
            if dx.abs() > tol || dy.abs() > tol {
                small = false;
            }
            centers[i].0 -= dx;
            centers[i].1 -= dy;
        }
        if small {
            break;
        }
    }
    let c = corrections(&centers);
    // R_i 2^s >= n |w_i| 2^s = n sqrt(re^2 + im^2) / den
    let nn = BigInt::from((n * n) as u64);
    let radii = c
        .iter()
        .map(|(re, im, den)| {
            let num = (re * re + im * im) * &nn;
            let d2 = den * den;
            let q = (&num + &d2 - BigInt::one()) / &d2;
            isqrt_ceil(&q) + BigInt::one()
        })
        .collect();
    Enclosure { centers, radii, s }
}

fn tag_name(h: usize) -> &'static str {
    ["(0,0)", "(1,0)", "(0,1)", "(1,1)", "phys"][h]
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("");
    match mode {
        "bounds" => {
            let t = Torus::new(args[2].parse().unwrap(), args[3].parse().unwrap());
            let jmax: usize = args[4].parse().unwrap();
            let pl = plan(&t, jmax);
            let n = 1usize << (t.nf - 1);
            let full = 1usize << t.nf;
            // Kronecker build: per sector and column, 2^|F| entries of H and |F| 2^(|F|-1)
            // butterflies of four products each; then n^3 per matrix product.
            let mut mults = 4 * n * (full + t.nf * full * 2) + 4 * n * n;
            mults += 4 * if jmax >= 8 { 2 * n * n * n } else if jmax >= 4 { n * n * n } else { 0 };
            println!(
                "torus {}x{}: edges {} faces {} cycles {} sector size {}",
                t.l1, t.l2, t.ne, t.nf, 1usize << (t.ne - t.nv + 1), n
            );
            for &j in JS.iter().filter(|&&j| j <= jmax) {
                println!(
                    "  Tr T^{}: degree <= {}, height bound 25^{} ({} bits)",
                    j,
                    (t.ne + t.nf) * j,
                    (t.ne + t.nf) * j,
                    height_bound(&t, j).bits()
                );
            }
            println!(
                "  plan: {} points x {} primes = {} evaluations, about {:.2e} modular products each",
                pl.points,
                pl.nprimes,
                pl.points * pl.nprimes,
                mults as f64
            );
            println!(
                "  memory per thread about {:.1} MB",
                (full + 6 * n * n) as f64 * 8.0 / 1e6
            );
        }
        "check" => {
            let t = Torus::new(args[2].parse().unwrap(), args[3].parse().unwrap());
            let jmax: usize = args[4].parse().unwrap();
            let nprimes: usize = args[5].parse().unwrap();
            let npoints: usize = args.get(6).map(|s| s.parse().unwrap()).unwrap_or((t.ne + t.nf) * jmax + 1);
            let ps = primes(nprimes);
            let n = 1usize << (t.nf - 1);
            println!("check {}x{}: jmax {} primes {} points z = 0, 1, ... ({} points)", t.l1, t.l2, jmax, nprimes, npoints);
            // 1. T(1) = V K V K
            for &p in &ps {
                let w = weights(p);
                let tm = dual_point(&t, 1, p, &w);
                if t.nf <= 9 {
                    for z in [0u64, 1, 2, 3, p - 1] {
                        assert_eq!(dual_point(&t, z, p, &w), dual_point_dense(&t, z, p, &w), "butterfly != dense");
                    }
                }
                let fine = dual_fine_vkvk(&t, p, &w);
                for h in 0..4 {
                    assert_eq!(tm[h], fine[h], "T(1) != VKVK in sector {}", h);
                }
                // T(0) is the projector onto the empty cycle
                let t0 = dual_point(&t, 0, p, &w);
                for h in 0..4 {
                    for s in 0..n {
                        for sp in 0..n {
                            let want = if h == 0 && s == 0 && sp == 0 { 1 } else { 0 };
                            assert_eq!(t0[h][s * n + sp], want);
                        }
                    }
                }
            }
            println!("  dual T(1) equals V K V K entrywise in all four sectors, mod each prime: ok");
            if t.nf <= 9 {
                println!("  Kronecker (butterfly) and dense filling tables agree at z = 0, 1, 2, 3, -1: ok");
            }
            println!("  dual T(0) equals the projector onto the empty cycle: ok");
            // 2. dual vs primal sector traces
            let start = Instant::now();
            let mut compared = 0;
            for &p in &ps {
                let w = weights(p);
                for zi in 0..npoints {
                    let z = if zi < npoints { zi as u64 } else { 0 };
                    let dv = dual_traces(&t, z, p, &w, jmax);
                    let pv = primal_traces(&t, z, p, &w);
                    for h in 0..4 {
                        for ji in 0..4 {
                            if JS[ji] > jmax {
                                continue;
                            }
                            assert_eq!(dv[h][ji], pv[h][ji], "dual != primal: p {} z {} sector {} j {}", p, z, h, JS[ji]);
                            compared += 1;
                        }
                    }
                }
                eprintln!("  prime {} done, {:.1} s", p, start.elapsed().as_secs_f64());
            }
            println!(
                "  dual and primal sector traces agree: {} comparisons (4 sectors, j in {{1,2,4,8}} up to {}, {} points, {} primes)",
                compared, jmax, npoints, nprimes
            );
        }
        "poly" => {
            let t = Torus::new(args[2].parse().unwrap(), args[3].parse().unwrap());
            let jmax: usize = args[4].parse().unwrap();
            let threads: usize = args[5].parse().unwrap();
            let start = Instant::now();
            let polys = exact_polys(&t, jmax, threads);
            print!("{}", write_polys(&t, &polys, jmax));
            eprintln!("poly done in {:.1} s", start.elapsed().as_secs_f64());
        }
        "analyze" => {
            let pf = read_polys(&args[2]);
            let m: usize = args[3].parse().unwrap();
            let (js, jd) = (m, 2 * m);
            println!("analyze {}x{} m = {} (short Tr T^{}, double Tr T^{})", pf.l1, pf.l2, m, js, jd);
            let d = pf.d.clone();
            // physical normalization and R71 cancellation
            for h in 0..5 {
                let zs = pf.get(h, js);
                let zd = pf.get(h, jd);
                let ds = d.pow(js as u32);
                let dd = d.pow(jd as u32);
                let vs: BigInt = zs.iter().sum();
                let vd: BigInt = zd.iter().sum();
                // kappa = 2 ln Zs(1) - ln Zd(1) = ln( vs^2 / vd ) since D^{2js} = D^{jd}
                let kappa = ln_ratio(&(&vs * &vs), &vd);
                let (os, ss) = trim(zs);
                let (od, sd) = trim(zd);
                println!(
                    "  {}: Zs(1) = {:.10e}, Zd(1) = {:.10e}, kappa(1) = {:.6e}; origin orders {} and {}; degrees {} and {}",
                    tag_name(h),
                    ratio_to_f64(&vs, &ds),
                    ratio_to_f64(&vd, &dd),
                    kappa,
                    os,
                    od,
                    os + ss.len() - 1,
                    od + sd.len() - 1
                );
                if h == 4 {
                    assert_eq!(zs[0], ds);
                    assert_eq!(zd[0], dd);
                    // series of 2 log Zs - log Zd up to degree m+1, exact rationals
                    use num_rational::BigRational;
                    let ser = |c: &Vec<BigInt>, dj: &BigInt, kmax: usize| -> Vec<BigRational> {
                        let a: Vec<BigRational> =
                            (0..=kmax).map(|k| BigRational::new(c.get(k).cloned().unwrap_or_default(), dj.clone())).collect();
                        let mut l = vec![BigRational::zero(); kmax + 1];
                        for k in 1..=kmax {
                            let mut acc = a[k].clone() * BigRational::from_integer(BigInt::from(k));
                            for i in 1..k {
                                acc -= l[i].clone() * BigRational::from_integer(BigInt::from(i)) * a[k - i].clone();
                            }
                            l[k] = acc / BigRational::from_integer(BigInt::from(k));
                        }
                        l
                    };
                    let kmax = m + 1;
                    let ls = ser(zs, &ds, kmax);
                    let ld = ser(zd, &dd, kmax);
                    let mut line = String::from("  phys: coefficients of 2 log Zs - log Zd:");
                    for k in 1..=kmax {
                        let c = ls[k].clone() * BigRational::from_integer(BigInt::from(2)) - ld[k].clone();
                        if k < m {
                            assert!(c.is_zero(), "R71 cancellation fails at degree {}", k);
                        }
                        line += &format!(" [{}] {}", k, if c.is_zero() { "0".to_string() } else { format!("{:.6e}", ratio_to_f64(c.numer(), c.denom())) });
                    }
                    println!("{}", line);
                }
            }
            if pf.polys.iter().any(|(h, _, _)| *h == 1) {
                let same = pf.get(1, js) == pf.get(2, js) && pf.get(1, jd) == pf.get(2, jd);
                println!("  sectors (1,0) and (0,1) identical: {}", same);
            }
            // gcd tests and roots
            let gp = primes(80)[79];
            for h in 0..5 {
                let (os, ss) = trim(pf.get(h, js));
                let (od, sd) = trim(pf.get(h, jd));
                let g = gcd_degree_mod(&ss, &sd, gp);
                println!(
                    "  {}: gcd(Zs, Zd) after removing z^{} and z^{}: degree {} mod p = {}{}",
                    tag_name(h),
                    os,
                    od,
                    g,
                    gp,
                    if g == 0 { " (hence 1 over Q)" } else { "" }
                );
                for (kind, strip, ord) in [("short", &ss, os), ("double", &sd, od)] {
                    let big = strip.iter().max().unwrap();
                    let a: Vec<f64> = strip.iter().map(|c| ratio_to_f64(c, big)).collect();
                    let (roots, iters, corr) = aberth(&a);
                    let mut by_seg: Vec<(f64, Cx)> = roots.iter().map(|&r| (dist_segment(r), r)).collect();
                    by_seg.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
                    let rmin = roots.iter().map(|r| r.abs()).fold(f64::INFINITY, f64::min);
                    let in1 = roots.iter().filter(|r| r.abs() < 1.0).count();
                    let in2 = roots.iter().filter(|r| r.abs() < 2.0).count();
                    // residual check: |p(r)|/(sum |a_k||r|^k)
                    let mut worst: f64 = 0.0;
                    for r in &roots {
                        let nr = newton_ratio(&a, *r);
                        worst = worst.max(nr.abs());
                    }
                    println!(
                        "    {} {}: degree {} (+origin {}), Aberth {} it (last rel. corr {:.1e}, max |p/p'| {:.1e}); min|z| {:.6}; zeros in |z|<1: {}, |z|<2: {}",
                        tag_name(h), kind, strip.len() - 1, ord, iters, corr, worst, rmin, in1, in2
                    );
                    for (k, (dseg, r)) in by_seg.iter().take(4).enumerate() {
                        println!(
                            "      nearest-to-[0,1] #{}: z = {:+.12} {:+.12}i, dist {:.9}, |z| {:.6}",
                            k + 1, r.re, r.im, dseg, r.abs()
                        );
                    }
                }
            }
        }
        "enclose" => {
            // enclose FILE m [sectors...]: exact Gerschgorin enclosure of every zero of the
            // stripped short and doubled traces; certified distance of the zero set to [0,1].
            let pf = read_polys(&args[2]);
            let m: usize = args[3].parse().unwrap();
            let hs: Vec<usize> = if args.len() > 4 { args[4..].iter().map(|x| x.parse().unwrap()).collect() } else { (0..5).collect() };
            let s: u64 = 192;
            let refine: usize = std::env::var("YM_R76_REFINE").ok().map(|v| v.parse().unwrap()).unwrap_or(60);
            let unit = |v: &BigInt| ratio_to_f64(v, &(BigInt::one() << s));
            println!("enclose {}x{} m = {}: disks |z - z_i| <= n|w_i| from exact Weierstrass corrections", pf.l1, pf.l2, m);
            for h in hs {
                let kinds: Vec<(&str, usize)> = [("short", m), ("double", 2 * m)]
                    .into_iter()
                    .filter(|(_, j)| pf.polys.iter().any(|(_, jj, _)| jj == j))
                    .collect();
                for (kind, j) in kinds {
                    let start = Instant::now();
                    let (ord, strip) = trim(pf.get(h, j));
                    let n = strip.len() - 1;
                    let big = strip.iter().max().unwrap();
                    let a: Vec<f64> = strip.iter().map(|c| ratio_to_f64(c, big)).collect();
                    let (roots, _, _) = aberth(&a);
                    let enc = enclose(&strip, &roots, s, refine);
                    let one = BigInt::one() << s;
                    let mut best_lb: Option<(BigInt, usize)> = None;
                    let mut near: Option<(f64, usize)> = None;
                    let mut rmax = BigInt::zero();
                    let mut mod_lb: Option<BigInt> = None;
                    let mut inside = [0usize; 2];
                    let mut straddle = [0usize; 2];
                    for i in 0..n {
                        let (x, y) = &enc.centers[i];
                        let lb = dist_seg_lb(x, y, s) - &enc.radii[i];
                        if best_lb.as_ref().map_or(true, |(b, _)| &lb < b) {
                            best_lb = Some((lb, i));
                        }
                        let d = dist_segment(roots[i]);
                        if near.map_or(true, |(b, _)| d < b) {
                            near = Some((d, i));
                        }
                        if enc.radii[i] > rmax {
                            rmax = enc.radii[i].clone();
                        }
                        let mlb = isqrt_floor(&(x * x + y * y)) - &enc.radii[i];
                        if mod_lb.as_ref().map_or(true, |b| &mlb < b) {
                            mod_lb = Some(mlb);
                        }
                        // disks entirely inside |z| < 1 and |z| < 2 (certified counts if none straddles)
                        let modub = isqrt_ceil(&(x * x + y * y)) + &enc.radii[i];
                        for (k, rad) in [1u64, 2].iter().enumerate() {
                            let rr = BigInt::from(*rad) << s;
                            if modub < rr {
                                inside[k] += 1;
                            } else if isqrt_floor(&(x * x + y * y)) - &enc.radii[i] <= rr {
                                straddle[k] += 1;
                            }
                        }
                    }
                    let mod_lb = mod_lb.unwrap();
                    let (lb, ilb) = best_lb.unwrap();
                    let (_, inear) = near.unwrap();
                    // isolation of the nearest disk
                    let (xi, yi) = &enc.centers[inear];
                    let ri = &enc.radii[inear];
                    let mut isolated = true;
                    for j in 0..n {
                        if j == inear {
                            continue;
                        }
                        let dx = xi - &enc.centers[j].0;
                        let dy = yi - &enc.centers[j].1;
                        let rs = ri + &enc.radii[j];
                        if &dx * &dx + &dy * &dy <= &rs * &rs {
                            isolated = false;
                            break;
                        }
                    }
                    // upper bound of the distance for the nearest disk
                    let ub = {
                        let d = if xi.is_negative() {
                            isqrt_ceil(&(xi * xi + yi * yi))
                        } else if xi > &one {
                            let dx = xi - &one;
                            isqrt_ceil(&(&dx * &dx + yi * yi))
                        } else {
                            yi.abs()
                        };
                        d + ri
                    };
                    println!(
                        "  {} {}: all nonzero zeros have |z| >= {:.9}; zeros in |z|<1: {}{}, in |z|<2: {}{}",
                        tag_name(h),
                        kind,
                        unit(&mod_lb),
                        inside[0],
                        if straddle[0] == 0 { "" } else { " (a disk straddles |z|=1)" },
                        inside[1],
                        if straddle[1] == 0 { "" } else { " (a disk straddles |z|=2)" }
                    );
                    println!(
                        "  {} {}: degree {} (+ z^{}); max disk radius {:.2e}; all zeros at distance >= {:.12} from [0,1] (attained at disk {}); nearest disk z = {:+.15} {:+.15}i radius {:.2e}, isolated: {}{} [{:.1} s]",
                        tag_name(h),
                        kind,
                        n,
                        ord,
                        unit(&rmax),
                        unit(&lb),
                        if ilb == inear { "nearest".to_string() } else { format!("{:+.6}{:+.6}i", roots[ilb].re, roots[ilb].im) },
                        unit(xi),
                        unit(yi),
                        unit(ri),
                        isolated,
                        if isolated { format!(" -> exactly one zero there, distance in [{:.15}, {:.15}]", unit(&(dist_seg_lb(xi, yi, s) - ri)), unit(&ub)) } else { String::new() },
                        start.elapsed().as_secs_f64()
                    );
                }
            }
        }
        "ctrace" => {
            // ctrace L1 L2 re im Zs1 Zd1: Tr_h T^2 and Tr_h T^4 at z = re + i im in complex double
            // precision with a rigorous forward error bound; Zs1, Zd1 are upper bounds for the
            // physical Tr T^2(1), Tr T^4(1) (from `value`), used to bound the |z| images.
            let t = Torus::new(args[2].parse().unwrap(), args[3].parse().unwrap());
            let z = Cx::new(args[4].parse().unwrap(), args[5].parse().unwrap());
            let zs1: f64 = args[6].parse().unwrap();
            let zd1: f64 = args[7].parse().unwrap();
            let n = 1usize << (t.nf - 1);
            let mats = dual_point_c(&t, z);
            let mut s2 = Cx::new(0.0, 0.0);
            let mut s4 = Cx::new(0.0, 0.0);
            for (h, tm) in mats.iter().enumerate() {
                let a = trace_sq_c(tm, n);
                let t2 = matmul_c(tm, tm, n);
                let b = trace_sq_c(&t2, n);
                println!("  {}: Tr T^2 = {:+.12e} {:+.12e}i, Tr T^4 = {:+.12e} {:+.12e}i", tag_name(h), a.re, a.im, b.re, b.im);
                s2 = s2.add(a);
                s4 = s4.add(b);
            }
            // depth: build <= 60, T^2 entries + n + 1, trace sums + n^2 + 1, sector sum + 4
            let k = (60 + n + 1 + n * n + 1 + 4) as f64;
            let eps = 2.83 * f64::EPSILON / 2.0;
            let gamma = ((1.0 + eps).ln() * k).exp_m1() * 1.01;
            let rho = z.abs().max(1.0);
            let deg2 = (2 * (t.ne + t.nf)) as i32;
            let err2 = gamma * rho.powi(deg2) * zs1;
            let err4 = gamma * rho.powi(2 * deg2) * zd1;
            println!(
                "ctrace {}x{} at z = {:+.17} {:+.17}i: physical Tr T^2 = {:+.12e} {:+.12e}i (|.| {:.6e}, error <= {:.3e}); Tr T^4 = {:+.12e} {:+.12e}i (|.| {:.6e}, error <= {:.3e}); gamma_K = {:.3e}",
                t.l1, t.l2, z.re, z.im, s2.re, s2.im, s2.abs(), err2, s4.re, s4.im, s4.abs(), err4, gamma
            );
            // nonvanishing of the physical Tr T^4 on |w - z| <= delta, delta >= distance from z to
            // the exact center plus the Rouche radius: |P(w) - P(z)| <= delta P'(rho + delta) and
            // P'(x) <= deg x^(deg-1) P(1) for x >= 1 (nonnegative coefficients).
            let delta = 4.0 * f64::EPSILON * z.abs().max(1.0);
            let d4 = 2 * deg2;
            let lip = delta * d4 as f64 * (rho + delta).powi(d4 - 1) * zd1;
            println!(
                "  Tr T^4 nonzero within {:.1e} of z: |value| {:.6e} > error {:.3e} + variation {:.3e}: {}",
                delta,
                s4.abs(),
                err4,
                lip,
                if s4.abs() > (err4 + lip) * 1.000001 { "CERTIFIED" } else { "NOT CERTIFIED" }
            );
        }
        "value" => {
            // value L1 L2 threads: exact Tr_h T^j(1), j = 1, 2, 4, and kappa(1) for m = 1, 2
            let t = Torus::new(args[2].parse().unwrap(), args[3].parse().unwrap());
            let threads: usize = args[4].parse().unwrap();
            let pl = plan(&t, 4);
            let ps = primes(pl.nprimes);
            let vals = eval_one(&t, &ps, 1, 4, threads);
            let d = BigInt::from_biguint(Sign::Plus, scale_d(&t));
            println!("value {}x{} at z = 1 ({} primes, last one a check)", t.l1, t.l2, ps.len());
            let mut tot = [BigInt::zero(), BigInt::zero(), BigInt::zero()];
            for h in 0..4 {
                let mut line = format!("  {}:", tag_name(h));
                for (ji, &j) in [1usize, 2, 4].iter().enumerate() {
                    let dj = d.pow(j as u32).to_biguint().unwrap();
                    let res: Vec<u64> = ps.iter().enumerate().map(|(pi, &p)| mulm(vals[pi][h][[0, 1, 2][ji]], (&dj % p).to_u64().unwrap(), p)).collect();
                    let k = ps.len() - 1;
                    let x = crt(&res[..k], &ps[..k]);
                    assert!(x <= height_bound(&t, j));
                    assert_eq!((&x % ps[k]).to_u64().unwrap(), res[k]);
                    let xi = BigInt::from_biguint(Sign::Plus, x);
                    line += &format!(" Tr T^{} = {:.10e}", j, ratio_to_f64(&xi, &d.pow(j as u32)));
                    tot[ji] += &xi;
                }
                println!("{}", line);
            }
            println!(
                "  phys: Tr T = {:.10e}, Tr T^2 = {:.10e}, Tr T^4 = {:.10e}; kappa(1) m=1: {:.7e}, m=2: {:.7e}",
                ratio_to_f64(&tot[0], &d),
                ratio_to_f64(&tot[1], &d.pow(2)),
                ratio_to_f64(&tot[2], &d.pow(4)),
                ln_ratio(&(&tot[0] * &tot[0]), &tot[1]),
                ln_ratio(&(&tot[1] * &tot[1]), &tot[2])
            );
        }
        "certify" => {
            // certify FILE m sector kind re im [rbits]
            let pf = read_polys(&args[2]);
            let m: usize = args[3].parse().unwrap();
            let h: usize = args[4].parse().unwrap();
            let kind = args[5].as_str();
            let c0 = Cx::new(args[6].parse().unwrap(), args[7].parse().unwrap());
            let rbits: u64 = args.get(8).map(|s| s.parse().unwrap()).unwrap_or(200);
            let (js, jd) = (m, 2 * m);
            let has_d = pf.polys.iter().any(|(hh, jj, _)| *hh == h && *jj == jd);
            let (_, ss) = trim(pf.get(h, js));
            let sd = if has_d { trim(pf.get(h, jd)).1 } else { ss.clone() };
            let (p, q) = if kind == "short" { (&ss, &sd) } else { (&sd, &ss) };
            let s = rbits + 160;
            let cert = certify_zero(p, c0, s, rbits);
            let (nz, log2q) = if has_d { certify_nonzero(q, &cert) } else { (false, f64::NAN) };
            let cre = dec(&cert.x, s, 40);
            let cim = dec(&cert.y, s, 40);
            let cf = Cx::new(ratio_to_f64(&cert.x, &(BigInt::one() << s)), ratio_to_f64(&cert.y, &(BigInt::one() << s)));
            println!(
                "certify {}x{} m={} sector {} {} zero near {:+.6}{:+.6}i",
                pf.l1, pf.l2, m, tag_name(h), kind, c0.re, c0.im
            );
            println!("  center c = {} + {} i (exact dyadic, 2^-{})", cre, cim, s);
            println!("  radius r = 2^-{}", rbits);
            println!("  Rouche: exactly one zero of the {} trace in |z-c| < r: {} [{}]", kind, if cert.ok { "CERTIFIED" } else { "FAILED" }, cert.detail);
            println!(
                "  other trace nonzero on |z-c| <= r: {} (log2 |other(c)| = {:.1} in scaled units)",
                if nz { "CERTIFIED" } else { "FAILED" },
                log2q
            );
            println!("  distance of the zero to [0,1]: {:.15} +- 2^-{}", dist_segment(cf), rbits);
            println!("  |zero| = {:.15} +- 2^-{}", cf.abs(), rbits);
            // which other sector traces vanish in the disk?
            let mut line = String::from("  other traces nonzero on the closed disk:");
            for hh in 0..5 {
                for (kk, jj) in [("short", js), ("double", jd)] {
                    if hh == h || !pf.polys.iter().any(|(a, b, _)| *a == hh && *b == jj) {
                        continue;
                    }
                    let (_, other) = trim(pf.get(hh, jj));
                    let (ok, _) = certify_nonzero(&other, &cert);
                    line += &format!(" {} {} {};", tag_name(hh), kk, if ok { "yes" } else { "NOT CERTIFIED" });
                }
            }
            println!("{}", line);
        }
        _ => {
            eprintln!("usage: see the header of ym_r76_sector_square.rs");
            std::process::exit(2);
        }
    }
}
