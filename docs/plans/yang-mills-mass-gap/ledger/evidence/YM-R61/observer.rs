//! Three center-winding bits at each time on the preregistered Wilson lattice.
#![allow(dead_code)]
#[path = "../../../../../../Rust/lattice-gauge/src/philox.rs"] mod philox;
#[path = "../../../../../../Rust/lattice-gauge/src/su2.rs"] mod su2;
#[path = "../../../../../../Rust/lattice-gauge/src/torus.rs"] mod torus;
#[path = "../../../../../../Rust/lattice-gauge/src/wilson.rs"] mod wilson;
use su2::Quaternion;
use wilson::{Lattice, Update};

fn winding_bits(field: &Lattice) -> Vec<Option<u8>> {
    let grid = &field.torus;
    let size = grid.side_lengths()[0];
    (0..grid.side_lengths()[3]).map(|time| {
        let mut bits = 0;
        for axis in 0..3 {
            let mut total = 0.0;
            let mut coords = [0, 0, 0, time];
            for u in 0..size {
                coords[(axis+1)%3] = u;
                for v in 0..size {
                    coords[(axis+2)%3] = v;
                    let mut site = grid.site_index(&coords);
                    let mut line = Quaternion::IDENTITY;
                    for _ in 0..size {
                        line = line.mul(field.links[grid.link_index(site, axis)]);
                        site = grid.neighbor(site, axis, true);
                    }
                    total += line.a[0];
                }
            }
            assert!(total.is_finite());
            if total == 0.0 { return None; }
            if total < 0.0 { bits |= 1 << axis; }
        }
        Some(bits)
    }).collect()
}

fn flip(field: &mut Lattice, axis: usize) {
    for site in 0..field.torus.site_count() {
        if field.torus.site_coordinates(site)[axis] == 0 {
            let link = field.torus.link_index(site, axis);
            field.links[link] = field.links[link].scale(-1.0);
        }
    }
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let linear = args.len() == 4 && args[3] == "linear";
    let midpoint = args.len() == 4 && args[3] == "midpoint";
    assert!(args.len() == 3 || linear || midpoint, "usage: three-windings CELL REPLICA [linear|midpoint]");
    let cell: usize = args[1].parse().unwrap();
    let replica: usize = args[2].parse().unwrap();
    let (n, beta, seed) = if midpoint {
        assert!(cell == 0 && replica < 12);
        (4, 2.375, 108701 + replica as u64)
    } else if linear {
        assert!(replica < 12);
        let (n,beta) = [(4,2.4),(4,2.35),(4,2.50)][cell];
        (n,beta,107401 + 20*cell as u64 + replica as u64)
    } else {
        assert!(replica < 8);
        let (n,beta) = [(4,2.4),(2,2.4),(4,0.0),(6,2.27),(6,2.285)][cell];
        (n,beta,106301 + 10*cell as u64 + replica as u64)
    };
    let shape = [2*n,2*n,2*n,n];
    let mut field = if replica % 2 == 0 { Lattice::hot(&shape,beta,seed,0) }
                    else { Lattice::cold(&shape,beta,seed,0) }.unwrap();
    field.threads = 1;
    for _ in 0..2048 { field.sweep_with(Update::HeatBath); }
    let original = winding_bits(&field);
    let plaquette = field.plaquette();
    for axis in 0..3 {
        flip(&mut field, axis);
        assert_eq!(field.plaquette(), plaquette);
        for (old,new) in original.iter().zip(winding_bits(&field)) {
            assert_eq!(old.map(|x| x^(1<<axis)), new);
        }
        flip(&mut field, axis);
        assert_eq!(winding_bits(&field), original);
    }
    println!("sweep\tm0\tm1\tm2\tm3\tm4\tm5\tm6\tm7\tties");
    for sweep in 1..=4096 {
        field.sweep_with(Update::HeatBath);
        let bits = winding_bits(&field);
        let mut counts = [0;8];
        let mut ties = 0;
        for t in 0..n {
            match (bits[t],bits[(t+n/2)%n]) {
                (Some(x),Some(y)) => counts[(x^y) as usize] += 1,
                _ => ties += 1,
            }
        }
        println!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",sweep,counts[0],counts[1],counts[2],
                 counts[3],counts[4],counts[5],counts[6],counts[7],ties);
    }
}
