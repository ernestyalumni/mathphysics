// Exhaustive parity enumeration through degree four on a periodic 4D Z2 stack.
use std::collections::{BTreeMap, BTreeSet, VecDeque};

type Site = [i32; 4];
type Face = (Site, usize, usize);
type Edge = (Site, usize);
type Counts = BTreeMap<([usize; 5], Option<Vec<usize>>), usize>;
const INACTIVE: [(usize, usize); 5] = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

fn shifted(mut x: Site, axis: usize, by: i32, sizes: Site) -> Site {
    x[axis] = (x[axis] + by).rem_euclid(sizes[axis]);
    x
}

fn boundary((x, i, j): Face, sizes: Site) -> [Edge; 4] {
    [
        (x, i),
        (shifted(x, i, 1, sizes), j),
        (shifted(x, j, 1, sizes), i),
        (x, j),
    ]
}

fn toggle<T: Ord + Copy>(set: &mut BTreeSet<T>, item: T) {
    if !set.remove(&item) {
        set.insert(item);
    }
}

fn border(faces: &BTreeSet<Face>, sizes: Site) -> BTreeSet<Edge> {
    let mut edges = BTreeSet::new();
    for &face in faces {
        for edge in boundary(face, sizes) {
            toggle(&mut edges, edge);
        }
    }
    edges
}

// Every surviving extension must pair the chosen unpaid transverse edge.
fn enumerate(selected: &mut BTreeSet<Face>, sizes: Site, hits: &mut BTreeSet<Vec<Face>>) {
    let debts = border(selected, sizes);
    let Some(&(x, i)) = debts.iter().find(|(_, i)| *i >= 2) else {
        hits.insert(selected.iter().copied().collect());
        return;
    };
    if selected.len() == 4 {
        return;
    }
    for j in 0..4 {
        if j == i {
            continue;
        }
        for anchor in [x, shifted(x, j, -1, sizes)] {
            let face = (anchor, i.min(j), i.max(j));
            if selected.insert(face) {
                enumerate(selected, sizes, hits);
                selected.remove(&face);
            }
        }
    }
}

// Solve boundary S = loop on each active plane by assigning dual face bits.
// None means zero Wilson expectation. Otherwise both S and its complement contribute.
fn native_fills(edges: &BTreeSet<Edge>, sizes: Site) -> Option<Vec<usize>> {
    let layers: BTreeSet<_> = edges.iter().map(|(x, _)| (x[2], x[3])).collect();
    let mut fills = Vec::new();
    for (z, w) in layers {
        let start = [0, 0, z, w];
        let mut queue = VecDeque::from([start]);
        let mut bits = BTreeMap::from([(start, false)]);
        while let Some(x) = queue.pop_front() {
            let bit = bits[&x];
            for axis in 0..2 {
                for direction in [-1, 1] {
                    let next = shifted(x, axis, direction, sizes);
                    let link_site = if direction == 1 { next } else { x };
                    let value = bit ^ edges.contains(&(link_site, 1 - axis));
                    match bits.get(&next) {
                        Some(&prior) if value != prior => return None,
                        Some(_) => {}
                        None => {
                            bits.insert(next, value);
                            queue.push_back(next);
                        }
                    }
                }
            }
        }
        let ones = bits.values().filter(|&&b| b).count();
        fills.push(ones.min(bits.len() - ones));
    }
    fills.sort();
    Some(fills)
}

fn count(sizes: Site) -> Counts {
    let volume = sizes.iter().product::<i32>() as usize;
    let mut incidences = Counts::new();
    for &(i, j) in &INACTIVE {
        let mut selected = BTreeSet::from([([0; 4], i, j)]);
        let mut hits = BTreeSet::new();
        enumerate(&mut selected, sizes, &mut hits);
        for faces in hits {
            let mut degree = [0; 5];
            for &(_, a, b) in &faces {
                degree[INACTIVE.iter().position(|&pair| pair == (a, b)).unwrap()] += 1;
            }
            let edges = border(&faces.into_iter().collect(), sizes);
            assert!(edges.iter().all(|(_, a)| *a < 2));
            *incidences
                .entry((degree, native_fills(&edges, sizes)))
                .or_default() += 1;
        }
    }
    // Any support missed after an early even subset splits into two even sets.
    let least = incidences
        .keys()
        .map(|(d, _)| d.iter().sum::<usize>())
        .min()
        .unwrap();
    assert!(2 * least > 4);
    for ((degree, _), number) in &mut incidences {
        let k: usize = degree.iter().sum();
        assert_eq!(*number * volume % k, 0);
        *number = *number * volume / k;
    }
    incidences
}

fn test(sizes: Site, ordinary: bool) -> Counts {
    let counts = count(sizes);
    println!("{sizes:?}, inactive order [02,03,12,13,23]");
    for ((degree, fills), number) in &counts {
        println!("  {degree:?} {fills:?}: {number}");
    }
    if ordinary {
        let volume = sizes.into_iter().product::<i32>() as usize;
        let expected = BTreeMap::from([
            (([2, 0, 2, 0, 0], Some(vec![1, 1])), volume),
            (([0, 2, 0, 2, 0], Some(vec![1, 1])), volume),
        ]);
        assert_eq!(counts, expected);
    }
    counts
}

fn raw_plane() {
    // All 2^18 link assignments of the 3x3 plane, with a=1/2.
    let link = |x: usize, y: usize, i: usize| 1u32 << (2 * ((y % 3) * 3 + x % 3) + i);
    let mut faces = Vec::new();
    for y in 0..3 {
        for x in 0..3 {
            faces.push(link(x, y, 0) ^ link(x + 1, y, 1) ^ link(x, y + 1, 0) ^ link(x, y, 1));
        }
    }
    let winding = link(0, 0, 0) ^ link(1, 0, 0) ^ link(2, 0, 0);
    let sign = |mask: u32, state: u32| 1i64 - 2 * i64::from((mask & state).count_ones() % 2);
    let (mut mass, mut face_moment, mut winding_moment) = (0i64, 0i64, 0i64);
    for state in 0..1 << 18 {
        let weight: i64 = faces.iter().map(|&f| 2 + sign(f, state)).product();
        mass += weight;
        face_moment += weight * sign(faces[0], state);
        winding_moment += weight * sign(winding, state);
    }
    assert_eq!(mass, (1i64 << 18) * 513);
    assert_eq!(face_moment * 513, mass * 258);
    assert_eq!(winding_moment, 0);
    println!("3x3 raw links: mass numerator {mass}, face {face_moment}, winding {winding_moment}; face mean 258/513");
}

fn main() {
    test([6, 12, 12, 12], true);
    test([12, 12, 12, 12], true);
    let short = test([3, 5, 5, 5], false);
    assert!(short
        .iter()
        .any(|((d, f), &n)| d.iter().sum::<usize>() == 3 && f.is_none() && n > 0));
    let transverse = test([5, 5, 2, 2], false);
    assert_eq!(transverse.get(&([0, 0, 0, 0, 4], Some(vec![]))), Some(&25));
    raw_plane();
    let a = 2.0_f64.powf(-1.0 / 9.0);
    let m_base = a + (1.0 / a - a) / 257.0;
    let m_double = a + (1.0 / a - a) / 65537.0;
    let difference = (1.0 / a - a) * (1.0 / 257.0 - 1.0 / 65537.0);
    let coeff = 4.0 * 10368.0 * difference * (m_base + m_double);
    println!("common-path quartic coefficient at a=2^(-1/9): {coeff:.10}");
}
