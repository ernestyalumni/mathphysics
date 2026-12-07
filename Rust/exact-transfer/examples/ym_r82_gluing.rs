//! YM-R82 checker: spatial gluing of the physical ratio H_m = log(Z_m^2 / Z_{2m}).
//!
//! From Rust/exact-transfer:
//!     cargo run --release --offline --example ym_r82_gluing -- <mode>
//! Modes: selftest, strip, strips, cubes, gauss.
//!
//! Z_2 Wilson theory with normalized Haar (uniform) measure on every spatial and temporal link and
//! plaquette weight 1 for U_p = +1 and w = exp(-2 beta) for U_p = -1, equal on spatial and temporal
//! plaquettes; time is periodic with n slices. For a spatial complex X, Z_n(X) is the full integral,
//! with every plaquette of X x Z_n counted once, and H_m(X) = log(Z_m(X)^2 / Z_{2m}(X)).
//!
//! A block Lambda = Lambda_1 u Lambda_2 with Lambda_1 n Lambda_2 = F has the gluing factor
//!     G_n = Z_n(Lambda) Z_n(F) / (Z_n(Lambda_1) Z_n(Lambda_2))
//! and the gluing correction
//!     Delta_m = H_m(Lambda) + H_m(F) - H_m(Lambda_1) - H_m(Lambda_2) = 2 log G_m - log G_{2m}.
//! Everything is an exact rational until it is printed: exp(-Delta_m) = G_{2m} / G_m^2 is formed and
//! compared with one exactly, so every printed sign is exact.
//!
//! Three independent contractions of Z_n are used:
//!   (raw)   transfer matrix on all spatial link configurations, temporal links summed explicitly;
//!   (char)  transfer matrix on the gauge-invariant characters chi_S, S an even edge set
//!           (electric eigenvalue c^(E-|S|) s^|S|, magnetic multiplier prod_p (c + s chi_dp),
//!           c = (1+w)/2, s = (1-w)/2);
//!   (face)  sum over the face spacetime field sigma (one representative per face gauge orbit) of the
//!           face weight times the two conditional interior traces, as in the gluing identity.
use std::collections::HashMap;
use std::env;

use exact_transfer::exact::{fmt_g, ln, Q};
use num_bigint::BigInt;
use num_traits::{One, Zero};

fn bi(v: i64) -> BigInt {
    BigInt::from(v)
}

fn qr(n: i64, d: i64) -> Q {
    Q::new(bi(n), bi(d))
}

fn qs(x: &Q) -> String {
    if x.denom().is_one() {
        format!("{}", x.numer())
    } else {
        format!("{}/{}", x.numer(), x.denom())
    }
}

fn pow_big(base: &BigInt, exponent: usize) -> BigInt {
    base.pow(exponent as u32)
}

// ------------------------------------------------------------------ cell complexes

#[derive(Clone)]
struct Complex {
    name: String,
    vertices: usize,
    edges: Vec<(usize, usize)>,
    plaquettes: Vec<Vec<usize>>,
}

/// The open 1-by-d strip of squares: bottom vertices 0..=d, top vertices d+1..=2d+1;
/// edges: bottom (i,i+1) = i, top = d+i, rung i = 2d+i; square i = {i, d+i, 2d+i, 2d+i+1}.
fn strip(d: usize) -> Complex {
    let mut edges = Vec::new();
    for i in 0..d {
        edges.push((i, i + 1));
    }
    for i in 0..d {
        edges.push((d + 1 + i, d + 2 + i));
    }
    for i in 0..=d {
        edges.push((i, d + 1 + i));
    }
    let plaquettes = (0..d).map(|i| vec![i, d + i, 2 * d + i, 2 * d + i + 1]).collect();
    Complex { name: format!("strip 1x{d}"), vertices: 2 * d + 2, edges, plaquettes }
}

/// The single edge (a face of the strips): two vertices, one edge, no plaquette.
fn single_edge() -> Complex {
    Complex { name: "edge".to_string(), vertices: 2, edges: vec![(0, 1)], plaquettes: vec![] }
}

/// The open box with lx, ly, lz unit cells along the axes (lz = 0 gives a planar rectangle).
fn open_box(lx: usize, ly: usize, lz: usize) -> Complex {
    let dims = [lx, ly, lz];
    let index = |x: usize, y: usize, z: usize| x + (lx + 1) * (y + (ly + 1) * z);
    let mut edge_index: HashMap<(usize, usize), usize> = HashMap::new();
    let mut edges = Vec::new();
    let mut coords = Vec::new();
    for z in 0..=lz {
        for y in 0..=ly {
            for x in 0..=lx {
                coords.push([x, y, z]);
            }
        }
    }
    for c in &coords {
        let v = index(c[0], c[1], c[2]);
        for axis in 0..3 {
            if c[axis] < dims[axis] {
                let mut d = *c;
                d[axis] += 1;
                edge_index.insert((v, axis), edges.len());
                edges.push((v, index(d[0], d[1], d[2])));
            }
        }
    }
    let mut plaquettes = Vec::new();
    for c in &coords {
        let v = index(c[0], c[1], c[2]);
        for a in 0..3 {
            for b in (a + 1)..3 {
                if c[a] < dims[a] && c[b] < dims[b] {
                    let mut ca = *c;
                    ca[a] += 1;
                    let mut cb = *c;
                    cb[b] += 1;
                    let va = index(ca[0], ca[1], ca[2]);
                    let vb = index(cb[0], cb[1], cb[2]);
                    plaquettes.push(vec![edge_index[&(v, a)], edge_index[&(va, b)], edge_index[&(vb, a)], edge_index[&(v, b)]]);
                }
            }
        }
    }
    Complex { name: format!("box {lx}x{ly}x{lz}"), vertices: coords.len(), edges, plaquettes }
}

/// Basis of the cycle space (even edge sets) over GF(2): fundamental cycles of a BFS spanning forest.
fn cycle_basis(c: &Complex) -> Vec<u64> {
    assert!(c.edges.len() <= 64);
    let mut adjacency = vec![Vec::new(); c.vertices];
    for (i, &(a, b)) in c.edges.iter().enumerate() {
        adjacency[a].push((b, i));
        adjacency[b].push((a, i));
    }
    let mut parent: Vec<Option<(usize, usize)>> = vec![None; c.vertices];
    let mut seen = vec![false; c.vertices];
    let mut tree = vec![false; c.edges.len()];
    for root in 0..c.vertices {
        if seen[root] {
            continue;
        }
        seen[root] = true;
        let mut queue = std::collections::VecDeque::from([root]);
        while let Some(v) = queue.pop_front() {
            for &(u, e) in &adjacency[v] {
                if !seen[u] {
                    seen[u] = true;
                    parent[u] = Some((v, e));
                    tree[e] = true;
                    queue.push_back(u);
                }
            }
        }
    }
    let path = |mut v: usize| {
        let mut mask = 0u64;
        while let Some((p, e)) = parent[v] {
            mask ^= 1u64 << e;
            v = p;
        }
        mask
    };
    let mut basis = Vec::new();
    for (e, &(a, b)) in c.edges.iter().enumerate() {
        if !tree[e] {
            basis.push(path(a) ^ path(b) ^ (1u64 << e));
        }
    }
    basis
}

fn cycle_space(c: &Complex) -> Vec<u64> {
    let basis = cycle_basis(c);
    (0..(1u64 << basis.len()))
        .map(|bits| basis.iter().enumerate().filter(|(i, _)| bits >> i & 1 == 1).fold(0u64, |m, (_, b)| m ^ b))
        .collect()
}

fn plaquette_mask(p: &[usize]) -> u64 {
    p.iter().fold(0u64, |m, &e| m ^ (1u64 << e))
}

// ------------------------------------------------------------------ integer matrices

type IM = Vec<Vec<BigInt>>;

fn multiply(a: &IM, b: &IM) -> IM {
    let n = a.len();
    let bt: IM = (0..n).map(|j| (0..n).map(|k| b[k][j].clone()).collect()).collect();
    a.iter()
        .map(|row| {
            bt.iter()
                .map(|col| {
                    let mut acc = BigInt::zero();
                    for (x, y) in row.iter().zip(col.iter()) {
                        if !x.is_zero() && !y.is_zero() {
                            acc += x * y;
                        }
                    }
                    acc
                })
                .collect()
        })
        .collect()
}

fn trace(a: &IM) -> BigInt {
    (0..a.len()).map(|i| a[i][i].clone()).sum()
}

fn trace_of_product(a: &IM, b: &IM) -> BigInt {
    let mut total = BigInt::zero();
    for (u, row) in a.iter().enumerate() {
        for (v, x) in row.iter().enumerate() {
            if !x.is_zero() {
                total += x * &b[v][u];
            }
        }
    }
    total
}

/// Exact Z_n for n = 1..=n_max from an integer matrix B with Z_n = Tr(B^n) / scale^n.
/// Uses B^k for k <= ceil(n_max/2) and Tr(B^(2k)) = Tr(B^k B^k), Tr(B^(2k+1)) = Tr(B^(k+1) B^k).
fn partition_functions(b: &IM, scale: &BigInt, n_max: usize) -> Vec<Q> {
    let half = (n_max + 1) / 2;
    let mut powers: Vec<IM> = vec![b.clone()];
    while powers.len() < half {
        let next = multiply(powers.last().unwrap(), b);
        powers.push(next);
    }
    let mut out = vec![Q::zero()];
    for n in 1..=n_max {
        let tr = if n <= half {
            trace(&powers[n - 1])
        } else {
            let k = n / 2;
            trace_of_product(&powers[n - k - 1], &powers[k - 1])
        };
        out.push(Q::new(tr, pow_big(scale, n)));
    }
    out
}

/// Weight data for w = p/q: c = (q+p)/(2q), s = (q-p)/(2q).
struct Coupling {
    p: i64,
    q: i64,
}

impl Coupling {
    fn w(&self) -> Q {
        qr(self.p, self.q)
    }
    fn c_num(&self) -> BigInt {
        bi(self.q + self.p)
    }
    fn s_num(&self) -> BigInt {
        bi(self.q - self.p)
    }
    fn d(&self) -> BigInt {
        bi(2 * self.q)
    }
}

/// (char) contraction: Z_n = Tr (M K)^n on the cycle space.
fn z_character(c: &Complex, k: &Coupling, n_max: usize) -> Vec<Q> {
    let cycles = cycle_space(c);
    let e_count = c.edges.len();
    let p_count = c.plaquettes.len();
    let boundaries: Vec<u64> = c.plaquettes.iter().map(|p| plaquette_mask(p)).collect();
    let mut shift: HashMap<u64, BigInt> = HashMap::new();
    let (cn, sn) = (k.c_num(), k.s_num());
    for subset in 0u64..(1u64 << p_count) {
        let size = subset.count_ones() as usize;
        let mask = (0..p_count).filter(|i| subset >> i & 1 == 1).fold(0u64, |m, i| m ^ boundaries[i]);
        let weight = pow_big(&cn, p_count - size) * pow_big(&sn, size);
        *shift.entry(mask).or_insert_with(BigInt::zero) += weight;
    }
    let electric: Vec<BigInt> = cycles
        .iter()
        .map(|s| {
            let size = s.count_ones() as usize;
            pow_big(&cn, e_count - size) * pow_big(&sn, size)
        })
        .collect();
    let b: IM = cycles
        .iter()
        .map(|s| {
            cycles
                .iter()
                .enumerate()
                .map(|(j, t)| shift.get(&(s ^ t)).cloned().unwrap_or_else(BigInt::zero) * &electric[j])
                .collect()
        })
        .collect();
    let scale = pow_big(&k.d(), p_count + e_count);
    partition_functions(&b, &scale, n_max)
}

/// (raw) contraction: all spatial link configurations, temporal links summed explicitly.
fn z_raw(c: &Complex, k: &Coupling, n_max: usize) -> Vec<Q> {
    let e_count = c.edges.len();
    let v_count = c.vertices;
    let p_count = c.plaquettes.len();
    let (p, q) = (bi(k.p), bi(k.q));
    let masks: Vec<u64> = c.plaquettes.iter().map(|pl| plaquette_mask(pl)).collect();
    let size = 1usize << e_count;
    let mut b: IM = vec![vec![BigInt::zero(); size]; size];
    for x in 0..size as u64 {
        let negative = masks.iter().filter(|m| (x & **m).count_ones() % 2 == 1).count();
        let magnetic = pow_big(&p, negative) * pow_big(&q, p_count - negative);
        for y in 0..size as u64 {
            let mut electric = BigInt::zero();
            for g in 0u64..(1u64 << v_count) {
                let mut mismatch = 0usize;
                for (e, &(u, v)) in c.edges.iter().enumerate() {
                    let bit = (x >> e ^ y >> e ^ g >> u ^ g >> v) & 1;
                    mismatch += bit as usize;
                }
                electric += pow_big(&p, mismatch) * pow_big(&q, e_count - mismatch);
            }
            b[x as usize][y as usize] = &magnetic * electric;
        }
    }
    let scale = pow_big(&q, p_count + e_count) * pow_big(&bi(2), v_count + e_count);
    partition_functions(&b, &scale, n_max)
}

fn h_value(z: &[Q], m: usize) -> Q {
    &z[m] * &z[m] / &z[2 * m]
}

/// The gluing factor G_n from four lists of partition functions.
fn gluing_factor(glued: &[Q], face: &[Q], first: &[Q], second: &[Q], n: usize) -> Q {
    &glued[n] * &face[n] / (&first[n] * &second[n])
}

fn lnq(x: &Q) -> f64 {
    ln(x)
}

// ------------------------------------------------------------------ (face) contraction for the strip

/// One side of the two-square strip, seen from the shared rung (face edge f = (u, v)).
struct Side {
    edges: Vec<usize>,
    interior_vertices: Vec<usize>,
    plaquettes: Vec<Vec<usize>>,
}

/// Conditional transfer of one side at one time step, given the face link a at time t and the face
/// temporal links gu, gv on the bond (t, t+1). Rows: interior link configuration at time t; columns:
/// at time t+1. Includes the uniform measure on the interior links (1/2^E) and the average over the
/// interior temporal links (1/2^V).
fn side_step(c: &Complex, side: &Side, face_edge: usize, w: &Q, a: u64, gu: u64, gv: u64) -> Vec<Vec<Q>> {
    let (fu, fv) = c.edges[face_edge];
    let ecount = side.edges.len();
    let vcount = side.interior_vertices.len();
    let size = 1usize << ecount;
    let link = |config: u64, e: usize| -> u64 {
        if e == face_edge {
            a
        } else {
            let pos = side.edges.iter().position(|&x| x == e).expect("edge of the side");
            config >> pos & 1
        }
    };
    let weight = |bit: u64| if bit == 1 { w.clone() } else { Q::one() };
    let norm = Q::new(BigInt::one(), BigInt::from(1u64 << (ecount + vcount)));
    let mut out = vec![vec![Q::zero(); size]; size];
    for x in 0..size as u64 {
        let mut magnetic = Q::one();
        for p in &side.plaquettes {
            let bit = p.iter().fold(0u64, |acc, &e| acc ^ link(x, e));
            magnetic *= weight(bit);
        }
        for y in 0..size as u64 {
            let mut electric = Q::zero();
            for g in 0u64..(1u64 << vcount) {
                let gauge = |vertex: usize| -> u64 {
                    if vertex == fu {
                        gu
                    } else if vertex == fv {
                        gv
                    } else {
                        let pos = side.interior_vertices.iter().position(|&z| z == vertex).expect("vertex");
                        g >> pos & 1
                    }
                };
                let mut term = Q::one();
                for (pos, &e) in side.edges.iter().enumerate() {
                    let (eu, ev) = c.edges[e];
                    term *= weight((x >> pos ^ y >> pos) & 1 ^ gauge(eu) ^ gauge(ev));
                }
                electric += term;
            }
            out[x as usize][y as usize] = &magnetic * &electric * &norm;
        }
    }
    out
}

fn qmul(a: &[Vec<Q>], b: &[Vec<Q>]) -> Vec<Vec<Q>> {
    let n = a.len();
    (0..n).map(|i| (0..n).map(|j| (0..n).map(|k| &a[i][k] * &b[k][j]).sum()).collect()).collect()
}

fn qtrace(a: &[Vec<Q>]) -> Q {
    (0..a.len()).map(|i| a[i][i].clone()).sum()
}

/// Face gauge-orbit representatives for a single face edge (u, v) at period n: a_t = +1, the
/// temporal links at u trivial except P on the last bond, those at v equal to pi_t (times P on the
/// last bond). Invariants: the n face temporal plaquettes pi_t and the Polyakov loop P. Every orbit has
/// 2^(2n-1) elements, so each representative carries weight 2^-(n+1) in the uniform average over
/// the 2^(3n) face configurations.
fn face_representatives(n: usize) -> Vec<(Vec<u64>, Vec<u64>, Vec<u64>, u64, u64)> {
    let mut reps = Vec::new();
    for bits in 0u64..(1u64 << n) {
        for polyakov in 0..2u64 {
            let a = vec![0u64; n];
            let mut gu = vec![0u64; n];
            gu[n - 1] = polyakov;
            let mut gv: Vec<u64> = (0..n).map(|t| bits >> t & 1).collect();
            gv[n - 1] ^= polyakov;
            reps.push((a, gu, gv, bits, polyakov));
        }
    }
    reps
}

struct FaceSum {
    z_glued: Q,
    z_first: Q,
    z_second: Q,
    z_face: Q,
    rows: Vec<(u64, u64, Q, Q, Q)>, // plaquette bits, Polyakov, W, Z^(1), Z^(2)
}

fn face_contraction(c: &Complex, face_edge: usize, sides: &[Side; 2], w: &Q, n: usize) -> FaceSum {
    let weight = |bit: u64| if bit == 1 { w.clone() } else { Q::one() };
    let rep_weight = Q::new(BigInt::one(), BigInt::from(1u64 << (n + 1)));
    let mut z = [Q::zero(), Q::zero(), Q::zero(), Q::zero()];
    let mut rows = Vec::new();
    // The conditional step depends on the face data (a_t, gu_t, gv_t) only: eight matrices per side.
    let steps: Vec<Vec<Vec<Vec<Q>>>> = sides
        .iter()
        .map(|side| (0..8u64).map(|key| side_step(c, side, face_edge, w, key & 1, key >> 1 & 1, key >> 2 & 1)).collect())
        .collect();
    for (a, gu, gv, bits, polyakov) in face_representatives(n) {
        let mut face_weight = Q::one();
        for t in 0..n {
            face_weight *= weight(a[t] ^ gu[t] ^ gv[t] ^ a[(t + 1) % n]);
        }
        let mut interior = Vec::new();
        for side_steps in steps.iter() {
            let mut product: Option<Vec<Vec<Q>>> = None;
            for t in 0..n {
                let step = &side_steps[(a[t] | gu[t] << 1 | gv[t] << 2) as usize];
                product = Some(match product {
                    None => step.clone(),
                    Some(prev) => qmul(&prev, step),
                });
            }
            interior.push(qtrace(&product.unwrap()));
        }
        z[0] += &face_weight * &interior[0] * &interior[1] * &rep_weight;
        z[1] += &face_weight * &interior[0] * &rep_weight;
        z[2] += &face_weight * &interior[1] * &rep_weight;
        z[3] += &face_weight * &rep_weight;
        rows.push((bits, polyakov, face_weight, interior[0].clone(), interior[1].clone()));
    }
    let [z_glued, z_first, z_second, z_face] = z;
    FaceSum { z_glued, z_first, z_second, z_face, rows }
}

fn two_square_sides() -> [Side; 2] {
    // strip(2): edges 0:(0,1) 1:(1,2) 2:(3,4) 3:(4,5) 4:(0,3) 5:(1,4) 6:(2,5); face edge 5 = (1,4).
    [
        Side { edges: vec![0, 2, 4], interior_vertices: vec![0, 3], plaquettes: vec![vec![0, 2, 4, 5]] },
        Side { edges: vec![1, 3, 6], interior_vertices: vec![2, 5], plaquettes: vec![vec![1, 3, 5, 6]] },
    ]
}

// ------------------------------------------------------------------ reports

const COUPLINGS: [(i64, i64); 5] = [(9, 10), (1, 2), (1, 4), (1, 10), (1, 100)];

fn print_gluing(label: &str, glued: &[Q], face: &[Q], first: &[Q], second: &[Q], m_max: usize) {
    println!("  {label}");
    println!("    Delta' = Delta_m - H(face) = H(glued) - H1 - H2; the last column is the exact test of H(glued) <= 2(H1 + H2).");
    println!("    m  H(glued)        H(face)         H(first)        H(second)       Delta_m         sign  Delta/(H1+H2)  Delta<=H1+H2  sign'  Delta'/(H1+H2)  H<=2(H1+H2)");
    for m in 1..=m_max {
        let h = |z: &[Q]| h_value(z, m);
        let g_m = gluing_factor(glued, face, first, second, m);
        let g_2m = gluing_factor(glued, face, first, second, 2 * m);
        let exp_minus_delta = &g_2m / (&g_m * &g_m);
        // identity check: exp(-Delta) from the four H values
        let from_h = h(first) * h(second) / (h(glued) * h(face));
        assert_eq!(exp_minus_delta, from_h, "gluing identity");
        let delta = -lnq(&exp_minus_delta);
        let (h_glued, h_face, h_first, h_second) = (lnq(&h(glued)), lnq(&h(face)), lnq(&h(first)), lnq(&h(second)));
        let sign = if exp_minus_delta < Q::one() {
            "+"
        } else if exp_minus_delta > Q::one() {
            "-"
        } else {
            "0"
        };
        // exact comparison Delta <= H1 + H2  <=>  exp(-Delta) >= exp(-H1) exp(-H2)
        let pieces = Q::one() / (h(first) * h(second));
        let bounded = exp_minus_delta >= pieces;
        // Delta' = H(glued) - H1 - H2: sign from exp(H(glued)) versus exp(H1) exp(H2)
        let product = h(first) * h(second);
        let sign_prime = if h(glued) > product {
            "+"
        } else if h(glued) < product {
            "-"
        } else {
            "0"
        };
        // H(glued) <= 2 (H1 + H2)  <=>  exp(H(glued)) <= (exp(H1) exp(H2))^2
        let doubled = h(glued) <= &product * &product;
        println!(
            "    {m}  {:<14}  {:<14}  {:<14}  {:<14}  {:<14}  {sign}     {:<13}  {:<12}  {sign_prime}      {:<13}  {}",
            fmt_g(h_glued, 8),
            fmt_g(h_face, 8),
            fmt_g(h_first, 8),
            fmt_g(h_second, 8),
            fmt_g(delta, 8),
            fmt_g(delta / (h_first + h_second), 6),
            bounded,
            fmt_g((h_glued - h_first - h_second) / (h_first + h_second), 6),
            doubled
        );
    }
}

fn mode_selftest() {
    let complexes = [strip(1), strip(2), single_edge(), open_box(1, 1, 0)];
    for (p, q) in [(1, 2), (1, 4), (2, 3)] {
        let k = Coupling { p, q };
        for c in &complexes {
            let a = z_character(c, &k, 6);
            let b = z_raw(c, &k, 6);
            assert_eq!(a, b, "raw and character contractions differ for {} at w = {p}/{q}", c.name);
            println!("selftest {:<10} w = {p}/{q}: Z_1..Z_6 agree (raw = char); Z_1 = {}", c.name, qs(&a[1]));
        }
    }
    let k = Coupling { p: 1, q: 4 };
    let z = z_character(&single_edge(), &k, 4);
    for n in 1..=4 {
        assert_eq!(z[n], qr(5, 8).pow(n as i32));
    }
    println!("selftest edge: Z_n = c^n with c = (1+w)/2, so H_m(edge) = 0 exactly");
    let cube = open_box(1, 1, 1);
    println!(
        "selftest cube: {} vertices, {} edges, {} plaquettes, cycle rank {}",
        cube.vertices,
        cube.edges.len(),
        cube.plaquettes.len(),
        cycle_basis(&cube).len()
    );
    let pair = open_box(2, 1, 1);
    println!(
        "selftest two cubes: {} vertices, {} edges, {} plaquettes, cycle rank {}",
        pair.vertices,
        pair.edges.len(),
        pair.plaquettes.len(),
        cycle_basis(&pair).len()
    );
}

fn mode_strip() {
    println!("Two squares glued along one rung (Z_2). Face = the shared rung: one edge, two vertices, no plaquette.");
    println!("Methods: (char) for all four blocks; (face) explicit sum over face gauge-orbit representatives.");
    let glued = strip(2);
    let sides = two_square_sides();
    for (p, q) in COUPLINGS {
        let k = Coupling { p, q };
        let w = k.w();
        let n_max = 20;
        let zg = z_character(&glued, &k, n_max);
        let z1 = z_character(&strip(1), &k, n_max);
        let zf = z_character(&single_edge(), &k, n_max);
        println!();
        println!("w = {p}/{q}");
        for n in 1..=8 {
            let face = face_contraction(&glued, 5, &sides, &w, n);
            assert_eq!(face.z_glued, zg[n], "glued Z_{n}");
            assert_eq!(face.z_first, z1[n], "first Z_{n}");
            assert_eq!(face.z_second, z1[n], "second Z_{n}");
            assert_eq!(face.z_face, zf[n], "face Z_{n}");
        }
        println!("  (face) = (char) exactly for Z_n of the strip, both squares and the face, n = 1..8");
        print_gluing("strip 1x2 = square u_rung square", &zg, &zf, &z1, &z1, 10);
    }
    // explicit boundary weights at n = 2, w = 1/4
    let k = Coupling { p: 1, q: 4 };
    let w = k.w();
    let n = 2;
    let face = face_contraction(&glued, 5, &sides, &w, n);
    println!();
    println!("Explicit boundary weights, w = 1/4, n = 2: face orbit (pi_0, pi_1, Polyakov P), face weight W,");
    println!("conditional interior integral Z^(1) (= Z^(2) by symmetry), density f = Z_n(F) Z^(1) / Z_n(square)");
    println!("with respect to the normalized face law mu^F = W / Z_n(F). Signs: 0 = +1, 1 = -1.");
    for (bits, polyakov, fw, i1, i2) in &face.rows {
        assert_eq!(i1, i2);
        let f = &face.z_face * i1 / &face.z_first;
        println!(
            "  pi = ({}, {}), P = {}: W = {:<6} Z^(1) = {:<22} f = {:<14} ({})",
            bits & 1,
            bits >> 1 & 1,
            polyakov,
            qs(fw),
            qs(i1),
            qs(&f),
            fmt_g(crate_to_f64(&f), 8)
        );
    }
    let g = &face.z_glued * &face.z_face / (&face.z_first * &face.z_second);
    println!("  G_2 = E_muF[f^2] = {} ({})", qs(&g), fmt_g(crate_to_f64(&g), 10));
    face_twist_moments();
}

/// The face laws at 2m and at m (doubled) on one space: X = d mu^F_2m / d(mu^F_m x mu^F_m).
/// For the single face edge, enumerate all raw face configurations of both copies and compare
/// E[X] = 1 and E[X^2] with 1/2 + ((w^2 - w + 1)/w)^2 / 2.
fn face_twist_moments() {
    println!();
    println!("Face twist X = d mu^F_2m / d(mu^F_m x mu^F_m) for the single face edge (exact enumeration):");
    for (p, q) in [(1, 2), (1, 4), (1, 10)] {
        let w = qr(p, q);
        let weight = |bit: u64| if bit == 1 { w.clone() } else { Q::one() };
        for m in 1..=2usize {
            let configs = 1u64 << (3 * m);
            let unpack = |s: u64| -> (Vec<u64>, Vec<u64>, Vec<u64>) {
                let a = (0..m).map(|t| s >> t & 1).collect();
                let gu = (0..m).map(|t| s >> (m + t) & 1).collect();
                let gv = (0..m).map(|t| s >> (2 * m + t) & 1).collect();
                (a, gu, gv)
            };
            let face_weight = |a: &[u64], gu: &[u64], gv: &[u64]| -> Q {
                let n = a.len();
                (0..n).fold(Q::one(), |acc, t| acc * weight(a[t] ^ gu[t] ^ gv[t] ^ a[(t + 1) % n]))
            };
            let mut z_m = Q::zero();
            for s in 0..configs {
                let (a, gu, gv) = unpack(s);
                z_m += face_weight(&a, &gu, &gv);
            }
            let (mut z_2m, mut first, mut second) = (Q::zero(), Q::zero(), Q::zero());
            for s in 0..configs {
                let (a, gu, gv) = unpack(s);
                let ws = face_weight(&a, &gu, &gv);
                for s2 in 0..configs {
                    let (a2, gu2, gv2) = unpack(s2);
                    let ws2 = face_weight(&a2, &gu2, &gv2);
                    let cat = |x: &[u64], y: &[u64]| -> Vec<u64> { x.iter().chain(y.iter()).cloned().collect() };
                    let w2m = face_weight(&cat(&a, &a2), &cat(&gu, &gu2), &cat(&gv, &gv2));
                    let pair = &ws * &ws2;
                    let ratio = &w2m / &pair;
                    z_2m += w2m.clone();
                    first += &pair * &ratio;
                    second += &pair * &ratio * &ratio;
                }
            }
            // normalize: pi = W_m W_m / Z_m^2, P(F) = Z_2m / Z_m^2 (uniform counting cancels)
            let purity = &z_2m / (&z_m * &z_m);
            let mean = &first / (&z_m * &z_m) / &purity;
            let second_moment = &second / (&z_m * &z_m) / (&purity * &purity);
            let formula = qr(1, 2) + qr(1, 2) * ((&w * &w - &w + Q::one()) / &w).pow(2);
            assert_eq!(mean, Q::one());
            assert_eq!(second_moment, formula);
            println!(
                "  w = {p}/{q}, m = {m}: P(F) = {}, E[X] = 1, E[X^2] = {} = 1/2 + ((w^2-w+1)/w)^2/2 ({})",
                qs(&purity),
                qs(&second_moment),
                fmt_g(crate_to_f64(&second_moment), 6)
            );
        }
    }
}

fn crate_to_f64(x: &Q) -> f64 {
    exact_transfer::exact::to_f64(x)
}

fn mode_strips() {
    println!("Strips glued along a rung (Z_2): asymmetric gluing 1x3 = 1x1 u 1x2, with doubles D1 = 1x2, D2 = 1x4.");
    let m_max = 8;
    for (p, q) in COUPLINGS {
        let k = Coupling { p, q };
        let n_max = 2 * m_max;
        let z: Vec<Vec<Q>> = (0..=4).map(|d| if d == 0 { vec![] } else { z_character(&strip(d), &k, n_max) }).collect();
        let ze = z_character(&single_edge(), &k, n_max);
        println!();
        println!("w = {p}/{q}");
        print_gluing("strip 1x3 = 1x1 u 1x2", &z[3], &ze, &z[1], &z[2], m_max);
        print_gluing("strip 1x4 = 1x2 u 1x2", &z[4], &ze, &z[2], &z[2], m_max);
        println!("    Cauchy-Schwarz on the face and the angle term J_n = -log[G_n(1,2) / sqrt(G_n(1,1) G_n(2,2))]:");
        for m in 1..=m_max {
            let g = |a: usize, b: usize, n: usize| gluing_factor(&z[a + b], &ze, &z[a], &z[b], n);
            let mut ok = true;
            let mut j = [0.0f64; 2];
            for (slot, n) in [m, 2 * m].into_iter().enumerate() {
                let lhs = g(1, 2, n) * g(1, 2, n);
                let rhs = g(1, 1, n) * g(2, 2, n);
                ok &= lhs <= rhs && g(1, 1, n) >= Q::one() && g(2, 2, n) >= Q::one();
                j[slot] = -0.5 * lnq(&(lhs / rhs));
            }
            // H(1x3) = (H(1x2) + H(1x4))/2 + J_2m - 2 J_m
            let lhs = lnq(&h_value(&z[3], m));
            let rhs = 0.5 * (lnq(&h_value(&z[2], m)) + lnq(&h_value(&z[4], m))) + j[1] - 2.0 * j[0];
            println!(
                "      m = {m}: G^2 <= G(D1) G(D2) and G(D) >= 1: {ok}; J_m = {}, J_2m = {}, J_2m - 2 J_m = {}; H(1x3) - [mean of doubles + J_2m - 2J_m] = {}",
                fmt_g(j[0], 6),
                fmt_g(j[1], 6),
                fmt_g(j[1] - 2.0 * j[0], 6),
                fmt_g(lhs - rhs, 3)
            );
        }
    }
}

fn mode_cubes() {
    println!("Two unit cubes glued along a unit square (Z_2). Face = the square: four edges, four vertices, one plaquette.");
    let m_max = 4;
    let cube = open_box(1, 1, 1);
    let pair = open_box(2, 1, 1);
    let square = open_box(1, 1, 0);
    for (p, q) in COUPLINGS {
        let k = Coupling { p, q };
        let n_max = 2 * m_max;
        let zp = z_character(&pair, &k, n_max);
        let zc = z_character(&cube, &k, n_max);
        let zs = z_character(&square, &k, n_max);
        println!();
        println!("w = {p}/{q}");
        print_gluing("box 2x1x1 = cube u_square cube", &zp, &zs, &zc, &zc, m_max);
        for n in 1..=n_max {
            let g = gluing_factor(&zp, &zs, &zc, &zc, n);
            assert!(g >= Q::one(), "reflection positivity: G_n(double) >= 1");
        }
        println!("    G_n(double) >= 1 for n = 1..{n_max} (exact)");
    }
}

fn atanh_series(x: f64) -> f64 {
    x.atanh()
}

fn mode_gauss() {
    println!("SU(2), compact weak-coupling (Gaussian) limit of the open strip (YM-R80a): one global color projection.");
    println!("Square: one color-vector oscillator, r + 1/r = 6.  Strip: modes mu = 3, 5 with a + 1/a = 5, b + 1/b = 7.");
    println!("H_m(square) = l(r^2m), H_m(strip) = l(a^2m) + l((ab)^m) + l(b^2m), l(x) = log((1+x)/(1-x)) = 2 atanh x.");
    let r = 3.0 - 8f64.sqrt();
    let a = (5.0 - 21f64.sqrt()) / 2.0;
    let b = (7.0 - 3.0 * 5f64.sqrt()) / 2.0;
    let l = |x: f64| 2.0 * atanh_series(x);
    println!("  r^2 = {}, a^2 = {}, ab = {}, b^2 = {}", fmt_g(r * r, 10), fmt_g(a * a, 10), fmt_g(a * b, 10), fmt_g(b * b, 10));
    println!("  cross = l((ab)^m), the color singlet with one quantum in each normal mode (absent for two separate squares);");
    println!("  split = l(a^2m) + l(b^2m) - 2 l(r^2m), from the splitting of the face-coupled modes mu = 4, 4 into 3, 5.");
    println!("    m  H(strip)        2 H(square)     Delta_m         Delta/(H1+H2)  cross           split           cross/Delta");
    for m in 1..=8 {
        let mi = m as i32;
        let h_strip = l((a * a).powi(mi)) + l((a * b).powi(mi)) + l((b * b).powi(mi));
        let h_square = l((r * r).powi(mi));
        let delta = h_strip - 2.0 * h_square;
        let cross = l((a * b).powi(mi));
        let split = l((a * a).powi(mi)) + l((b * b).powi(mi)) - 2.0 * h_square;
        println!(
            "    {m}  {:<14}  {:<14}  {:<14}  {:<13}  {:<14}  {:<14}  {}",
            fmt_g(h_strip, 8),
            fmt_g(2.0 * h_square, 8),
            fmt_g(delta, 8),
            fmt_g(delta / (2.0 * h_square), 6),
            fmt_g(cross, 8),
            fmt_g(split, 8),
            fmt_g(cross / delta, 6)
        );
    }
    println!("  As m grows, Delta/(H1+H2) ~ (a^2/r^2)^m / 2 with a^2/r^2 = {}.", fmt_g(a * a / (r * r), 8));
}

// ------------------------------------------------------------------ Gaussian limit on open boxes (R-37)

/// Color-vector oscillator modes of the open box with lx, ly, lz edges per side (YM-R80a open cube):
/// for a multi-index k with p >= 2 nonzero entries, multiplicity p - 1 and mu = sum 4 sin^2(pi k_i / (2(L_i + 1))).
fn box_modes(lx: usize, ly: usize, lz: usize) -> Vec<(f64, usize)> {
    let s2 = |k: usize, l: usize| {
        let x = (std::f64::consts::PI * k as f64 / (2.0 * (l as f64 + 1.0))).sin();
        4.0 * x * x
    };
    let mut modes = Vec::new();
    for kx in 0..=lx {
        for ky in 0..=ly {
            for kz in 0..=lz {
                let p = [kx, ky, kz].iter().filter(|&&k| k > 0).count();
                if p >= 2 {
                    modes.push((s2(kx, lx) + s2(ky, ly) + s2(kz, lz), p - 1));
                }
            }
        }
    }
    modes
}

/// log W_n = log of the vacuum-normalized Gaussian partition function with one global color projection:
/// W_n = int (2/pi) sin^2 phi prod_modes [(1-q)(1 - 2q cos 2phi + q^2)]^(-mult) dphi, q = r(mu)^n,
/// r + 1/r = 2 + mu. Trapezoid rule on the periodic integrand with `nodes` points, in logarithms.
fn log_w(modes: &[(f64, usize)], n: usize, nodes: usize) -> f64 {
    let ratio = |mu: f64| {
        let t = 2.0 + mu;
        (t - (t * t - 4.0).sqrt()) / 2.0
    };
    let qs: Vec<(f64, f64)> = modes.iter().map(|&(mu, mult)| (ratio(mu).powi(n as i32), mult as f64)).collect();
    let mut logs = Vec::with_capacity(nodes);
    for j in 0..nodes {
        let phi = std::f64::consts::PI * (j as f64 + 0.5) / nodes as f64;
        let mut value = (2.0 * phi.sin() * phi.sin()).ln();
        let c = (2.0 * phi).cos();
        for &(q, mult) in &qs {
            value -= mult * ((1.0 - q).ln() + (1.0 - 2.0 * q * c + q * q).ln());
        }
        logs.push(value);
    }
    let top = logs.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    top + (logs.iter().map(|v| (v - top).exp()).sum::<f64>() / nodes as f64).ln()
}

fn h_gauss(modes: &[(f64, usize)], m: usize, nodes: usize) -> f64 {
    2.0 * log_w(modes, m, nodes) - log_w(modes, 2 * m, nodes)
}

fn mode_gauss_boxes() {
    println!("SU(2) Gaussian limit (beta -> infinity at fixed box and period) on open boxes, one global color projection.");
    println!("H_m = 2 log W_m - log W_2m, W_n by a periodic trapezoid rule in the class angle (2048 and 4096 nodes).");
    // validation against closed forms and published values
    let a = (5.0 - 21f64.sqrt()) / 2.0;
    let b = (7.0 - 3.0 * 5f64.sqrt()) / 2.0;
    let r = 3.0 - 8f64.sqrt();
    let l = |x: f64| 2.0 * x.atanh();
    for m in 1..=4usize {
        let mi = m as i32;
        let strip = h_gauss(&box_modes(2, 1, 0), m, 2048);
        let closed = l((a * a).powi(mi)) + l((a * b).powi(mi)) + l((b * b).powi(mi));
        let square = h_gauss(&box_modes(1, 1, 0), m, 2048);
        let closed_square = l((r * r).powi(mi));
        println!(
            "  check m = {m}: strip {} vs closed form {} ; square {} vs closed form {}",
            fmt_g(strip, 12),
            fmt_g(closed, 12),
            fmt_g(square, 12),
            fmt_g(closed_square, 12)
        );
    }
    for (side, m) in [(4usize, 2usize), (16, 8)] {
        let cube = box_modes(side, side, side);
        println!(
            "  check open cube L = {side}, m = {m}: H_m = {} (2048 nodes), {} (4096 nodes)",
            fmt_g(h_gauss(&cube, m, 2048), 8),
            fmt_g(h_gauss(&cube, m, 4096), 8)
        );
    }
    println!();
    println!("Doubling: glued = (2L)xLxL, halves = LxLxL, face = LxL plate; Delta' = H(glued) - 2 H(half), c = Delta'/(2 H(half)).");
    println!("    L  m   H(glued)        H(half)         H(face)         Delta_m         Delta'_m        c");
    for side in [1usize, 2, 3, 4, 6, 8] {
        for m in [side, 2 * side] {
            let glued = box_modes(2 * side, side, side);
            let half = box_modes(side, side, side);
            let face = box_modes(side, side, 0);
            let (hg, hh, hf) = (h_gauss(&glued, m, 4096), h_gauss(&half, m, 4096), h_gauss(&face, m, 4096));
            println!(
                "    {side}  {m:<2}  {:<14}  {:<14}  {:<14}  {:<14}  {:<14}  {}",
                fmt_g(hg, 8),
                fmt_g(hh, 8),
                fmt_g(hf, 8),
                fmt_g(hg + hf - 2.0 * hh, 8),
                fmt_g(hg - 2.0 * hh, 8),
                fmt_g((hg - 2.0 * hh) / (2.0 * hh), 6)
            );
        }
    }
}

fn main() {
    let mode = env::args().nth(1).unwrap_or_else(|| "selftest".to_string());
    match mode.as_str() {
        "selftest" => mode_selftest(),
        "strip" => mode_strip(),
        "strips" => mode_strips(),
        "cubes" => mode_cubes(),
        "gauss" => mode_gauss(),
        "gauss-boxes" => mode_gauss_boxes(),
        _ => {
            eprintln!("usage: ym_r82_gluing selftest|strip|strips|cubes|gauss|gauss-boxes");
            std::process::exit(2);
        }
    }
}
