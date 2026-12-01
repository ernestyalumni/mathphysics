//! Opposite-slice signs of direction-zero winding loops on the registered Wilson torus.
#![allow(dead_code)]
#[path = "../../../../../../Rust/lattice-gauge/src/philox.rs"] mod philox;
#[path = "../../../../../../Rust/lattice-gauge/src/su2.rs"] mod su2;
#[path = "../../../../../../Rust/lattice-gauge/src/torus.rs"] mod torus;
#[path = "../../../../../../Rust/lattice-gauge/src/wilson.rs"] mod wilson;
use su2::Quaternion;
use wilson::{Lattice, Update};

fn signs(field: &Lattice) -> Vec<i32> {
    let grid = &field.torus;
    let l = grid.side_lengths()[0];
    let n = grid.side_lengths()[3];
    let mut result = Vec::with_capacity(n);
    for t in 0..n {
        let mut sum = 0.0;
        for y in 0..l {
            for z in 0..l {
                let mut site = grid.site_index(&[0,y,z,t]);
                let mut line = Quaternion::IDENTITY;
                for _ in 0..l {
                    line = line.mul(field.links[grid.link_index(site,0)]);
                    site = grid.neighbor(site,0,true);
                }
                sum += line.a[0];
            }
        }
        assert!(sum.is_finite());
        result.push(if sum>0.0 {1} else if sum<0.0 {-1} else {0});
    }
    result
}

fn center_flip(field: &mut Lattice) {
    for site in 0..field.torus.site_count() {
        if field.torus.site_coordinates(site)[0] == 0 {
            let link = field.torus.link_index(site,0);
            field.links[link] = field.links[link].scale(-1.0);
        }
    }
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let followup = args.len()==4 && args[3]=="replication";
    assert!(args.len()==3 || followup,"usage: winding <cell> <replica> [replication]");
    let cell: usize = args[1].parse().unwrap();
    let replica: usize = args[2].parse().unwrap();
    let (n,beta,base,burn,meas) = if followup {
        assert!(replica<8);
        let (n,beta) = [(4,2.4),(2,2.4),(6,2.27),(8,2.37),(6,2.285),(8,2.385),(4,2.04),(4,2.07)][cell];
        (n,beta,105101,2048,4096)
    } else {
        assert!(replica<4);
        let (n,beta) = [(2,0.0),(2,2.4),(2,4.0),(4,2.4)][cell];
        (n,beta,104901,256,512)
    };
    let seed = base+10*cell as u64+replica as u64;
    let shape = [2*n,2*n,2*n,n];
    let mut field = if replica%2 == 0 {Lattice::hot(&shape,beta,seed,0)} else {Lattice::cold(&shape,beta,seed,0)}.unwrap();
    field.threads=1;
    for _ in 0..burn { field.sweep_with(Update::HeatBath); }
    let old = signs(&field);
    let plaquette = field.plaquette();
    center_flip(&mut field);
    assert_eq!(field.plaquette(),plaquette);
    assert!(old.iter().zip(signs(&field)).all(|(a,b)| *a == -b));
    center_flip(&mut field);
    assert_eq!(signs(&field),old);
    println!("sweep\tproduct_sum\tsign_sum\tzero_slices");
    for sweep in 0..meas {
        field.sweep_with(Update::HeatBath);
        let o = signs(&field);
        let corr: i32 = (0..n).map(|t| o[t]*o[(t+n/2)%n]).sum();
        println!("{}\t{}\t{}\t{}", sweep+1,corr,o.iter().sum::<i32>(),o.iter().filter(|v| **v==0).count());
    }
}
