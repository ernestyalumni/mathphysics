//! YM-DS1rr: independent exact recheck of the Z2 hereditary weighted
//! plaquette certificate of the YM-DS1r supplement (reviewed commit ec8c7217).
//! Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-DS1rr/registration.md.
//!
//! Model (YM-DS1 E1, E2, E6; YM-W4 E4): 4D Z2 gauge theory, weight
//! exp(beta sum_p sigma_p), e^(2 beta) = 47/40, links of the fifteen W4F
//! classes fixed to +1, plaquette blocks, weighted Hamming metric, every
//! nonempty sub-block, boundary data enlarged to independent signs.
//! W1 by exact successive shortest paths, checked by an exact dual.
//! Standard library only; own 512-bit unsigned integers.

use std::cmp::Ordering;
use std::collections::HashMap;

const L: usize = 8;
const LIMBS: usize = 8;
const SCALE: u64 = 1_000_000_000_000; // round-up grid 1e-12

// ------------------------------------------------------------ big integers

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Big([u64; LIMBS]);

impl Big {
    fn zero() -> Big {
        Big([0; LIMBS])
    }
    fn from_u128(x: u128) -> Big {
        let mut a = [0u64; LIMBS];
        a[0] = x as u64;
        a[1] = (x >> 64) as u64;
        Big(a)
    }
    fn is_zero(&self) -> bool {
        self.0.iter().all(|&x| x == 0)
    }
    fn bits(&self) -> u32 {
        for i in (0..LIMBS).rev() {
            if self.0[i] != 0 {
                return 64 * i as u32 + 64 - self.0[i].leading_zeros();
            }
        }
        0
    }
    fn add(&self, o: &Big) -> Big {
        let mut r = [0u64; LIMBS];
        let mut carry = 0u128;
        for i in 0..LIMBS {
            let s = self.0[i] as u128 + o.0[i] as u128 + carry;
            r[i] = s as u64;
            carry = s >> 64;
        }
        assert!(carry == 0, "add overflow");
        Big(r)
    }
    fn sub(&self, o: &Big) -> Big {
        let mut r = [0u64; LIMBS];
        let mut borrow = 0i128;
        for i in 0..LIMBS {
            let d = self.0[i] as i128 - o.0[i] as i128 - borrow;
            if d < 0 {
                r[i] = (d + (1i128 << 64)) as u64;
                borrow = 1;
            } else {
                r[i] = d as u64;
                borrow = 0;
            }
        }
        assert!(borrow == 0, "sub underflow");
        Big(r)
    }
    fn cmp(&self, o: &Big) -> Ordering {
        for i in (0..LIMBS).rev() {
            match self.0[i].cmp(&o.0[i]) {
                Ordering::Equal => continue,
                x => return x,
            }
        }
        Ordering::Equal
    }
    fn mul(&self, o: &Big) -> Big {
        let mut r = [0u128; 2 * LIMBS + 1];
        for i in 0..LIMBS {
            if self.0[i] == 0 {
                continue;
            }
            let mut carry = 0u128;
            for j in 0..LIMBS {
                let cur = r[i + j] + (self.0[i] as u128) * (o.0[j] as u128) + carry;
                r[i + j] = cur & 0xFFFF_FFFF_FFFF_FFFF;
                carry = cur >> 64;
            }
            let mut k = i + LIMBS;
            while carry != 0 {
                let cur = r[k] + carry;
                r[k] = cur & 0xFFFF_FFFF_FFFF_FFFF;
                carry = cur >> 64;
                k += 1;
            }
        }
        for k in LIMBS..2 * LIMBS + 1 {
            assert!(r[k] == 0, "mul overflow");
        }
        let mut a = [0u64; LIMBS];
        for k in 0..LIMBS {
            a[k] = r[k] as u64;
        }
        Big(a)
    }
    fn mul_u64(&self, k: u64) -> Big {
        self.mul(&Big::from_u128(k as u128))
    }
    fn min<'a>(&'a self, o: &'a Big) -> &'a Big {
        if self.cmp(o) == Ordering::Greater {
            o
        } else {
            self
        }
    }
}

/// smallest q with q * den >= num (q < 2^50 asserted)
fn ceil_div(num: &Big, den: &Big) -> u64 {
    let (mut lo, mut hi) = (0u64, 1u64 << 50);
    assert!(den.mul_u64(hi).cmp(num) != Ordering::Less, "quotient too large");
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if den.mul_u64(mid).cmp(num) != Ordering::Less {
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    lo
}

// ------------------------------------------------------------ transport

#[derive(Clone, Copy)]
struct Flow {
    dir: i8, // +1: from y to y|bit, -1: reverse, 0: none
    mag: Big,
}

struct Transport {
    cost: Big,
    zz: Big,
    dual_ok: bool,
    augmentations: u32,
}

/// exact W1 between the laws exp(beta E) of the two field sets on {+-1}^m,
/// d = sum_i w_i [y_i != y'_i]; returns cost and normalizer product
fn transport(s: i64, h0: &[i64], h1: &[i64], w: &[u64], p47: &[u128], p40: &[u128], stats: &mut Stats) -> Transport {
    let m = h0.len();
    let n = 1usize << m;
    let big_m = 5 * m as i64 + 1;
    let weight = |h: &[i64], y: usize| -> u128 {
        let mut e = 0i64;
        let mut prod = 1i64;
        for i in 0..m {
            let yi = if (y >> i) & 1 == 1 { -1 } else { 1 };
            e += h[i] * yi;
            prod *= yi;
        }
        e += s * prod;
        assert!(e.abs() <= big_m && (big_m + e) % 2 == 0, "energy parity or range");
        let a = ((big_m + e) / 2) as usize;
        let b = ((big_m - e) / 2) as usize;
        p47[a].checked_mul(p40[b]).expect("weight overflow")
    };
    let a0: Vec<u128> = (0..n).map(|y| weight(h0, y)).collect();
    let a1: Vec<u128> = (0..n).map(|y| weight(h1, y)).collect();
    let mut z0 = 0u128;
    let mut z1 = 0u128;
    for y in 0..n {
        assert!(a0[y] < (1u128 << 117) && a1[y] < (1u128 << 117), "weight bits");
        z0 += a0[y];
        z1 += a1[y];
    }
    assert!(z0 < (1u128 << 121) && z1 < (1u128 << 121), "normalizer bits");
    let bz0 = Big::from_u128(z0);
    let bz1 = Big::from_u128(z1);
    // supplies D_y = a0_y z1 - a1_y z0
    let mut src = vec![false; n];
    let mut rem = vec![Big::zero(); n];
    let mut orig = vec![(false, Big::zero()); n];
    for y in 0..n {
        let p = Big::from_u128(a0[y]).mul(&bz1);
        let q = Big::from_u128(a1[y]).mul(&bz0);
        let (pos, mag) = match p.cmp(&q) {
            Ordering::Less => (false, q.sub(&p)),
            _ => (true, p.sub(&q)),
        };
        assert!(mag.bits() <= 242, "supply bits");
        src[y] = pos;
        rem[y] = mag;
        orig[y] = (pos, mag);
    }
    // edges indexed by (y with bit i clear, i)
    let mut flow = vec![Flow { dir: 0, mag: Big::zero() }; n * m];
    let edge = |y: usize, i: usize| -> (usize, i8) {
        // index and sign of direction y -> y^bit
        if (y >> i) & 1 == 0 {
            (y * m + i, 1)
        } else {
            ((y ^ (1 << i)) * m + i, -1)
        }
    };
    let arc_cost = |flow: &Vec<Flow>, u: usize, i: usize| -> i64 {
        let (e, sg) = edge(u, i);
        if flow[e].dir == -sg && !flow[e].mag.is_zero() {
            -(w[i] as i64)
        } else {
            w[i] as i64
        }
    };
    let mut augmentations = 0u32;
    loop {
        let any_src = (0..n).any(|y| src[y] && !rem[y].is_zero());
        if !any_src {
            break;
        }
        // multi-source Bellman-Ford
        let mut dist: Vec<Option<i64>> = (0..n)
            .map(|y| if src[y] && !rem[y].is_zero() { Some(0) } else { None })
            .collect();
        let mut pred: Vec<Option<(usize, usize)>> = vec![None; n];
        for _ in 0..n {
            let mut changed = false;
            for u in 0..n {
                if let Some(du) = dist[u] {
                    for i in 0..m {
                        let v = u ^ (1 << i);
                        let c = arc_cost(&flow, u, i);
                        if dist[v].map_or(true, |dv| du + c < dv) {
                            dist[v] = Some(du + c);
                            pred[v] = Some((u, i));
                            changed = true;
                        }
                    }
                }
            }
            if !changed {
                break;
            }
        }
        // nearest sink
        let mut t = usize::MAX;
        for y in 0..n {
            if !src[y] && !rem[y].is_zero() {
                if t == usize::MAX || dist[y].unwrap() < dist[t].unwrap() {
                    t = y;
                }
            }
        }
        assert!(t != usize::MAX, "supply left without demand");
        // path back to a source
        let mut path: Vec<(usize, usize)> = Vec::new(); // (u, i) arcs u -> u^bit
        let mut v = t;
        while let Some((u, i)) = pred[v] {
            path.push((u, i));
            v = u;
            assert!(path.len() <= 4 * n, "predecessor cycle");
        }
        let s_node = v;
        assert!(src[s_node] && !rem[s_node].is_zero(), "path does not start at a source");
        let mut amt = *rem[s_node].min(&rem[t]);
        for &(u, i) in &path {
            if arc_cost(&flow, u, i) < 0 {
                let (e, _) = edge(u, i);
                amt = *amt.min(&flow[e].mag);
            }
        }
        assert!(!amt.is_zero(), "zero augmentation");
        for &(u, i) in &path {
            let (e, sg) = edge(u, i);
            let f = flow[e];
            if f.dir == -sg {
                match f.mag.cmp(&amt) {
                    Ordering::Greater => flow[e].mag = f.mag.sub(&amt),
                    Ordering::Equal => flow[e] = Flow { dir: 0, mag: Big::zero() },
                    Ordering::Less => flow[e] = Flow { dir: sg, mag: amt.sub(&f.mag) },
                }
            } else {
                flow[e] = Flow { dir: sg, mag: f.mag.add(&amt) };
            }
        }
        rem[s_node] = rem[s_node].sub(&amt);
        rem[t] = rem[t].sub(&amt);
        augmentations += 1;
    }
    for y in 0..n {
        assert!(rem[y].is_zero(), "demand left");
    }
    // independent conservation check against the original supplies
    for y in 0..n {
        let mut out = Big::zero();
        let mut inn = Big::zero();
        for i in 0..m {
            let (e, sg) = edge(y, i);
            if flow[e].dir == sg {
                out = out.add(&flow[e].mag);
            } else if flow[e].dir == -sg {
                inn = inn.add(&flow[e].mag);
            }
        }
        let (pos, mag) = orig[y];
        if pos {
            assert!(out == inn.add(&mag), "conservation at source");
        } else {
            assert!(inn == out.add(&mag), "conservation at sink");
        }
    }
    let mut cost = Big::zero();
    for y in 0..n {
        for i in 0..m {
            if (y >> i) & 1 == 0 {
                cost = cost.add(&flow[y * m + i].mag.mul_u64(w[i]));
            }
        }
    }
    assert!(cost.bits() <= 300, "cost bits");
    // dual certificate: potentials p <= 0 from Bellman-Ford with virtual root
    let mut p = vec![0i64; n];
    let mut stable = false;
    for _ in 0..=n {
        let mut changed = false;
        for u in 0..n {
            for i in 0..m {
                let v = u ^ (1 << i);
                let c = arc_cost(&flow, u, i);
                if p[u] + c < p[v] {
                    p[v] = p[u] + c;
                    changed = true;
                }
            }
        }
        if !changed {
            stable = true;
            break;
        }
    }
    let mut dual_ok = stable;
    if stable {
        // phi = -p; check |phi_u - phi_v| <= w on every edge, then sum D phi = cost
        for u in 0..n {
            for i in 0..m {
                let v = u ^ (1 << i);
                if (p[u] - p[v]).abs() > w[i] as i64 {
                    dual_ok = false;
                }
            }
        }
        let mut pos = Big::zero();
        let mut neg = Big::zero();
        for y in 0..n {
            let phi = -p[y];
            assert!(phi >= 0);
            let (sgn, mag) = orig[y];
            let term = mag.mul_u64(phi as u64);
            if sgn {
                pos = pos.add(&term);
            } else {
                neg = neg.add(&term);
            }
        }
        if pos != neg.add(&cost) {
            dual_ok = false;
        }
    }
    stats.solves += 1;
    if !dual_ok {
        stats.dual_failures += 1;
    }
    Transport { cost, zz: bz0.mul(&bz1), dual_ok, augmentations }
}

struct Stats {
    solves: u64,
    dual_failures: u64,
    lookups: u64,
    max_aug: u32,
}

// ------------------------------------------------------------ lattice

fn link_id(y: [usize; 4], mu: usize) -> usize {
    (((y[0] * L + y[1]) * L + y[2]) * L + y[3]) * 4 + mu
}

fn site_of(id: usize) -> ([usize; 4], usize) {
    let mu = id % 4;
    let mut r = id / 4;
    let mut y = [0usize; 4];
    for j in (0..4).rev() {
        y[j] = r % L;
        r /= L;
    }
    (y, mu)
}

fn class_of(id: usize) -> usize {
    let (y, mu) = site_of(id);
    4 * (y[0] % 2 + 2 * (y[1] % 2) + 4 * (y[2] % 2) + 8 * (y[3] % 2)) + mu
}

fn shift(y: [usize; 4], mu: usize) -> [usize; 4] {
    let mut z = y;
    z[mu] = (z[mu] + 1) % L;
    z
}

fn main() {
    // W4F forest of YM-W4 E4, (x0x1x2x3; mu)
    let forest: [(&str, usize); 15] = [
        ("0000", 0), ("0000", 1), ("0000", 2), ("0000", 3), ("1100", 0), ("1100", 2),
        ("1010", 2), ("1010", 3), ("0110", 1), ("1001", 3), ("0101", 1), ("0011", 1),
        ("1011", 1), ("0111", 0), ("1111", 2),
    ];
    let mut fixed_class = [false; 64];
    for (bits, mu) in forest.iter() {
        let b: Vec<usize> = bits.chars().map(|c| if c == '1' { 1 } else { 0 }).collect();
        fixed_class[4 * (b[0] + 2 * b[1] + 4 * b[2] + 8 * b[3]) + mu] = true;
    }
    // weights of the reviewed output (positive integers; any positive choice is valid)
    let weight_list: [(usize, u64); 49] = [
        (4, 585557), (5, 608950), (6, 605110), (7, 679735), (8, 813541), (9, 553953),
        (10, 688892), (11, 806927), (13, 701456), (15, 872703), (16, 674227), (17, 761274),
        (18, 678079), (19, 663247), (20, 794735), (21, 722644), (24, 820579), (26, 888448),
        (27, 899428), (28, 865992), (29, 762428), (30, 769826), (31, 765274), (32, 773281),
        (33, 816916), (34, 817443), (35, 711771), (36, 893788), (37, 827137), (38, 903984),
        (40, 873429), (42, 954759), (43, 912719), (44, 918842), (45, 858689), (46, 922263),
        (47, 806311), (48, 767305), (50, 870850), (51, 903536), (52, 950902), (54, 685925),
        (55, 842738), (57, 852711), (58, 855742), (59, 969145), (60, 1000000), (61, 937685),
        (63, 890441),
    ];
    let mut wcls = [0u64; 64];
    for &(c, w) in weight_list.iter() {
        assert!(!fixed_class[c], "weight on a fixed class");
        wcls[c] = w;
    }
    let free_classes: Vec<usize> = (0..64).filter(|&c| !fixed_class[c]).collect();
    let mut checks = 0u64;
    let mut fails = 0u64;
    let mut check = |ok: bool, what: &str| {
        checks += 1;
        if !ok {
            fails += 1;
            println!("FAIL {}", what);
        }
    };
    check(free_classes.len() == 49, "49 free classes");
    check(free_classes.iter().all(|&c| wcls[c] > 0), "a weight for every free class");
    let missing: Vec<usize> = (0..64).filter(|&c| fixed_class[c]).collect();
    println!("fixed classes {:?}", missing);
    check(missing == vec![0, 1, 2, 3, 12, 14, 22, 23, 25, 39, 41, 49, 53, 56, 62], "fixed class list");

    // plaquettes
    let nlinks = L * L * L * L * 4;
    let mut plaqs: Vec<[usize; 4]> = Vec::new();
    for a in 0..L {
        for b in 0..L {
            for c in 0..L {
                for d in 0..L {
                    let y = [a, b, c, d];
                    for mu in 0..4 {
                        for nu in mu + 1..4 {
                            plaqs.push([
                                link_id(y, mu),
                                link_id(shift(y, mu), nu),
                                link_id(shift(y, nu), mu),
                                link_id(y, nu),
                            ]);
                        }
                    }
                }
            }
        }
    }
    let mut of_link: Vec<Vec<usize>> = vec![Vec::new(); nlinks];
    for (pi, p) in plaqs.iter().enumerate() {
        for &e in p {
            of_link[e].push(pi);
        }
    }
    let fixed = |e: usize| fixed_class[class_of(e)];
    check(of_link.iter().all(|v| v.len() == 6), "six plaquettes per link");
    // partner incidences and free-partner histogram per class
    let mut hist = [0usize; 19];
    let mut incid_ok = true;
    for &c in &free_classes {
        let mu = c % 4;
        let x = c / 4;
        let y = [4 + (x & 1), 4 + ((x >> 1) & 1), 4 + ((x >> 2) & 1), 4 + ((x >> 3) & 1)];
        let k = link_id(y, mu);
        assert!(class_of(k) == c);
        let mut inc = 0;
        let mut partners: Vec<usize> = Vec::new();
        for &pi in &of_link[k] {
            for &e in &plaqs[pi] {
                if e != k {
                    inc += 1;
                    if !fixed(e) && !partners.contains(&e) {
                        partners.push(e);
                    }
                }
            }
        }
        if inc != 18 {
            incid_ok = false;
        }
        hist[partners.len()] += 1;
    }
    check(incid_ok, "eighteen partner incidences");
    println!("free-partner histogram per class: 10:{} 11:{} 12:{} 13:{} 14:{} 15:{}", hist[10], hist[11], hist[12], hist[13], hist[14], hist[15]);
    check(hist[10] == 1 && hist[11] == 6 && hist[12] == 5 && hist[13] == 13 && hist[14] == 11 && hist[15] == 13, "histogram");

    let mut p47 = vec![1u128; 22];
    let mut p40 = vec![1u128; 22];
    for i in 1..22 {
        p47[i] = p47[i - 1] * 47;
        p40[i] = p40[i - 1] * 40;
    }
    check(p47[21] < (1u128 << 117), "47^21 < 2^117");

    // the class ceiling (620/49) tanh(2 beta)/2 > 1 with tanh(2beta) = (47^2-40^2)/(47^2+40^2)
    let tn = 47u128 * 47 - 40 * 40;
    let td = 47u128 * 47 + 40 * 40;
    println!("tanh(2 beta) = {}/{}; ceiling ratio = {}/{}", tn, td, 620 * tn, 49 * td * 2);
    check(620 * tn > 49 * td * 2, "single-link ceiling ratio > 1");

    // per-row upper sums of the reviewed output, units of 1e-10 (sum of block
    // coefficients, each rounded up to 1e-10), for the comparison only
    let reviewed: [(usize, u64); 49] = [
        (4, 59108131745), (5, 59034756011), (6, 58894427128), (7, 58875309970),
        (8, 58817515029), (9, 58991130688), (10, 58727891497), (11, 58774405047),
        (13, 59232565708), (15, 58996235108), (16, 58892992246), (17, 58772631851),
        (18, 58856838891), (19, 58783147655), (20, 58983157335), (21, 59034640682),
        (24, 58829180869), (26, 58910095405), (27, 59000148872), (28, 58701010296),
        (29, 58793022279), (30, 58699874997), (31, 58703437763), (32, 58758419507),
        (33, 58677621040), (34, 58682480569), (35, 58836010317), (36, 58871405520),
        (37, 58935749344), (38, 58788366784), (40, 58748039619), (42, 58790846483),
        (43, 58903518502), (44, 58630648868), (45, 58751864558), (46, 58641143228),
        (47, 58783710272), (48, 58941814264), (50, 59027120296), (51, 58805777324),
        (52, 58678810891), (54, 58625242941), (55, 58710490427), (57, 58615414611),
        (58, 58629608553), (59, 58691573067), (60, 58648326721), (61, 58771196369),
        (63, 58746385146),
    ];
    let reviewed_blocks: [(usize, usize); 49] = [
        (4, 47), (5, 47), (6, 42), (7, 43), (8, 54), (9, 39), (10, 42), (11, 52), (13, 57),
        (15, 62), (16, 50), (17, 45), (18, 49), (19, 42), (20, 60), (21, 52), (24, 54), (26, 62),
        (27, 62), (28, 54), (29, 52), (30, 45), (31, 49), (32, 52), (33, 45), (34, 52), (35, 49),
        (36, 62), (37, 54), (38, 62), (40, 54), (42, 62), (43, 62), (44, 54), (45, 54), (46, 53),
        (47, 52), (48, 52), (50, 62), (51, 62), (52, 62), (54, 42), (55, 54), (57, 45), (58, 52),
        (59, 62), (60, 62), (61, 62), (63, 59),
    ];
    let mut agree_rows = 0usize;
    let mut stats = Stats { solves: 0, dual_failures: 0, lookups: 0, max_aug: 0 };
    let mut cache: HashMap<Vec<i64>, (Big, Big)> = HashMap::new();
    let mut total_pairs_free = 0usize;
    let mut total_pairs_any = 0usize;
    let mut worst = (0u64, 0usize);
    let mut struct_ok = true;
    println!("row class blocks(free partner) blocks(any partner) upper_sum_1e-12 ratio");
    for &c in &free_classes {
        let mu = c % 4;
        let x = c / 4;
        let y = [4 + (x & 1), 4 + ((x >> 1) & 1), 4 + ((x >> 2) & 1), 4 + ((x >> 3) & 1)];
        let k = link_id(y, mu);
        let wk = wcls[c];
        // partners of k (any)
        let mut partner = vec![false; nlinks];
        for &pi in &of_link[k] {
            for &e in &plaqs[pi] {
                if e != k {
                    partner[e] = true;
                }
            }
        }
        let mut row_sum = 0u64;
        let mut blocks_free = 0usize;
        let mut blocks_any = 0usize;
        for (pi, p) in plaqs.iter().enumerate() {
            if p.contains(&k) {
                continue;
            }
            let bset: Vec<usize> = p.iter().cloned().filter(|&e| !fixed(e)).collect();
            if bset.is_empty() {
                continue;
            }
            if p.iter().any(|&e| partner[e]) {
                blocks_any += 1;
            }
            if !bset.iter().any(|&e| partner[e]) {
                continue;
            }
            blocks_free += 1;
            let mb = bset.len();
            // largest W1 / (zz) as an exact fraction (cost, zz)
            let mut best_cost = Big::zero();
            let mut best_zz = Big::from_u128(1);
            for mask in 1usize..(1 << mb) {
                let q: Vec<usize> = (0..mb).filter(|&t| (mask >> t) & 1 == 1).map(|t| bset[t]).collect();
                let m = q.len();
                // per active link: (f, a, r)
                let mut far: Vec<(i64, i64, i64)> = Vec::new();
                for &i in &q {
                    let (mut f, mut a, mut r) = (0i64, 0i64, 0i64);
                    let mut others = 0;
                    for &qi in &of_link[i] {
                        if qi == pi {
                            continue;
                        }
                        others += 1;
                        let pq = &plaqs[qi];
                        // structure: meets the central plaquette only in i, no other block link
                        let meet = pq.iter().filter(|e| p.contains(e)).count();
                        if meet != 1 || bset.iter().any(|&b| b != i && pq.contains(&b)) {
                            struct_ok = false;
                        }
                        if pq.contains(&k) {
                            a += 1;
                        } else if pq.iter().filter(|&&e| e != i).all(|&e| fixed(e)) {
                            f += 1;
                        } else {
                            r += 1;
                        }
                    }
                    if others != 5 || a > 1 {
                        struct_ok = false;
                    }
                    far.push((f, a, r));
                }
                let svals: Vec<i64> = if m == mb { vec![1] } else { vec![1, -1] };
                let wq: Vec<u64> = q.iter().map(|&i| wcls[class_of(i)]).collect();
                // enumerate u_i in -r..r step 2, v_i in -a..a step 2
                let ranges: Vec<(i64, i64)> = far.iter().map(|&(_, a, r)| (r, a)).collect();
                let mut counters: Vec<(i64, i64)> = ranges.iter().map(|&(r, a)| (-r, -a)).collect();
                loop {
                    let any_v = counters.iter().any(|&(_, v)| v != 0);
                    if any_v {
                        let h0: Vec<i64> = (0..m).map(|t| far[t].0 + counters[t].0 + counters[t].1).collect();
                        let h1: Vec<i64> = (0..m).map(|t| far[t].0 + counters[t].0 - counters[t].1).collect();
                        for &s in &svals {
                            let mut trip: Vec<(i64, i64, u64)> = (0..m).map(|t| (h0[t], h1[t], wq[t])).collect();
                            trip.sort();
                            let mut key: Vec<i64> = vec![s];
                            for &(a0, a1, ww) in &trip {
                                key.push(a0);
                                key.push(a1);
                                key.push(ww as i64);
                            }
                            stats.lookups += 1;
                            let (cost, zz) = if let Some(v) = cache.get(&key) {
                                *v
                            } else {
                                let hs0: Vec<i64> = trip.iter().map(|t| t.0).collect();
                                let hs1: Vec<i64> = trip.iter().map(|t| t.1).collect();
                                let ws: Vec<u64> = trip.iter().map(|t| t.2).collect();
                                let tr = transport(s, &hs0, &hs1, &ws, &p47, &p40, &mut stats);
                                stats.max_aug = stats.max_aug.max(tr.augmentations);
                                let _ = tr.dual_ok;
                                cache.insert(key, (tr.cost, tr.zz));
                                (tr.cost, tr.zz)
                            };
                            if cost.mul(&best_zz).cmp(&best_cost.mul(&zz)) == Ordering::Greater {
                                best_cost = cost;
                                best_zz = zz;
                            }
                        }
                    }
                    // next counter
                    let mut t = 0;
                    loop {
                        if t == m {
                            break;
                        }
                        let (r, a) = ranges[t];
                        if counters[t].1 < a {
                            counters[t].1 += 2;
                            break;
                        }
                        counters[t].1 = -a;
                        if counters[t].0 < r {
                            counters[t].0 += 2;
                            break;
                        }
                        counters[t].0 = -r;
                        t += 1;
                    }
                    if t == m {
                        break;
                    }
                }
            }
            let best = ceil_div(&best_cost.mul_u64(SCALE), &best_zz.mul_u64(wk));
            row_sum += best;
        }
        total_pairs_free += blocks_free;
        total_pairs_any += blocks_any;
        if row_sum > worst.0 {
            worst = (row_sum, c);
        }
        let rev = reviewed.iter().find(|r| r.0 == c).unwrap().1;
        let rev_blocks = reviewed_blocks.iter().find(|r| r.0 == c).unwrap().1;
        // 100 ceil_1e-10(C) - ceil_1e-12(C) lies in (-1, 100) for each block
        let diff = 100 * rev as i128 - row_sum as i128;
        let agree = rev_blocks == blocks_free && diff > -(blocks_free as i128) && diff < 100 * blocks_free as i128;
        if agree {
            agree_rows += 1;
        }
        println!(
            "row {:>2} {:>3} {:>3} {:>15} {:.12}  reviewed-x100 minus mine {:>6} agree {}",
            c,
            blocks_free,
            blocks_any,
            row_sum,
            row_sum as f64 / (6.0 * SCALE as f64),
            diff,
            agree
        );
    }
    println!("rows agreeing with the reviewed output: {} of 49", agree_rows);
    check(struct_ok, "structure of the other plaquettes");
    println!("pairs with a free partner {}, with any partner {}", total_pairs_free, total_pairs_any);
    check(total_pairs_free == 2604, "2604 pairs");
    println!(
        "transport solves {} (cached patterns {}), lookups {}, dual failures {}, max augmentations {}",
        stats.solves,
        cache.len(),
        stats.lookups,
        stats.dual_failures,
        stats.max_aug
    );
    check(stats.dual_failures == 0, "every dual certificate closes");
    let six = 6 * SCALE;
    println!(
        "worst class {} upper {}/{} = {:.12}; passes {}",
        worst.1,
        worst.0,
        six,
        worst.0 as f64 / six as f64,
        worst.0 < six
    );
    check(worst.0 < six, "every row below one");
    println!("checks {} failures {}", checks, fails);
}
