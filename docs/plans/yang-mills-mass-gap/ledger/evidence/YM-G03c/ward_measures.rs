use lattice_gauge::{su2::Quaternion, wilson::Lattice};
use std::io::{self, Write};

const PLANES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

fn inner(q: Quaternion, v: Quaternion) -> f64 {
    q.a[1] * v.a[1] + q.a[2] * v.a[2] + q.a[3] * v.a[3]
}

fn moments(
    lattice: &Lattice,
    paths: &[[[usize; 4]; 6]],
    pairs: &[(usize, usize, f64)],
) -> [f64; 4] {
    let mut total = [0.; 4];
    for row in paths {
        let faces = row.map(|[a, b, c, d]| {
            lattice.links[a]
                .mul(lattice.links[b])
                .mul(lattice.links[c].conj())
                .mul(lattice.links[d].conj())
        });
        for q in faces {
            total[0] += q.a[0] / 6.;
            total[1] += inner(q, q) / 6.;
        }
        for &(i, j, sign) in pairs {
            total[2] += sign * inner(faces[i], faces[j]) / 12.;
        }
        total[3] += inner(faces[0], faces[5]);
    }
    total.map(|z| z / (paths.len() as f64))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cell: usize = args[1].parse().unwrap();
    let rep: u32 = args[2].parse().unwrap();
    let (side, beta) = [(4, 1.), (4, 2.), (4, 2.4), (4, 3.), (6, 2.4)][cell];
    assert!(rep < 8);
    let seed = 0x43bc_0000_0000_u64 + (cell as u64) * 0x10000 + rep as u64;
    let mut lat = if rep % 2 == 0 {
        Lattice::cold(&[side; 4], beta, seed, rep)
    } else {
        Lattice::hot(&[side; 4], beta, seed, rep)
    }
    .unwrap();
    lat.threads = 1;
    let paths: Vec<_> = (0..lat.torus.site_count())
        .map(|site| PLANES.map(|(i, j)| lat.torus.plaquette_links(site, i, j)))
        .collect();
    let mut pairs = Vec::new();
    for (k, &(a, b)) in PLANES.iter().enumerate() {
        for (l, &(c, d)) in PLANES.iter().enumerate().skip(k + 1) {
            let sign = (a == c) as i32 + (b == d) as i32 - (a == d) as i32 - (b == c) as i32;
            if sign != 0 {
                pairs.push((k, l, sign as f64));
            }
        }
    }
    assert_eq!(pairs.len(), 12);
    let mut bin = [0.; 4];
    let mut out = io::BufWriter::new(io::stdout().lock());
    writeln!(out, "side\tbeta\treplica\tbin\tm\tv\tw\tdisjoint").unwrap();
    for step in 1..=10000 {
        lat.update(2);
        if step % 256 == 0 {
            lat.reunitarize();
        }
        if step <= 2000 {
            continue;
        }
        let row = moments(&lat, &paths, &pairs);
        if step == 2001 {
            assert!((row[0] - lat.plaquette()).abs() < 1e-12);
        }
        for i in 0..4 {
            bin[i] += row[i] / 100.;
        }
        if step % 100 == 0 {
            let [m, v, w, d] = bin;
            writeln!(
                out,
                "{side}\t{beta}\t{rep}\t{}\t{m:.17e}\t{v:.17e}\t{w:.17e}\t{d:.17e}",
                (step - 2000) / 100
            )
            .unwrap();
            out.flush().unwrap();
            bin = [0.; 4];
        }
    }
}
