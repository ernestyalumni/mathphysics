// Appended to a private build copy of glued.rs, so the pilot reuses the exact
// plaquette evaluator, update, Philox streams, incidence rules and checkerboard.
impl GluedLattice {
    pub fn temporal_stage(
        d: usize,
        n: usize,
        beta: f64,
        seed: u64,
        stage: usize,
    ) -> Result<(Self, usize, usize), String> {
        let mut lattice = Self::hot(d, n, beta, 0.5, seed)?;
        let time = d - 1;
        let mut plaquettes = Vec::new();
        let mut kind = Vec::new();
        let mut changed = 0;
        let mut pair = None;
        for x in 0..lattice.torus.site_count() {
            for i in 0..d {
                for j in i + 1..d {
                    let torus = &lattice.torus;
                    let next_i = torus.neighbor(x, i, true);
                    let next_j = torus.neighbor(x, j, true);
                    let ordinary = Plaquette {
                        links: [
                            torus.link_index(x, i),
                            torus.link_index(next_i, j),
                            torus.link_index(next_j, i),
                            torus.link_index(x, j),
                        ],
                        forward: [true, true, false, false],
                    };
                    if j != time || torus.site_coordinate(x, time) % n != n - 1 {
                        plaquettes.push(ordinary);
                        kind.push(0);
                        continue;
                    }
                    let start = (1..n).fold(x, |site, _| torus.neighbor(site, time, false));
                    let mut separate = ordinary;
                    separate.links[2] = torus.link_index(start, i);
                    if changed == stage {
                        pair = Some((plaquettes.len(), plaquettes.len() + 1));
                        plaquettes.extend([separate, ordinary]);
                        kind.extend([2, 1]);
                    } else {
                        plaquettes.push(if changed < stage { ordinary } else { separate });
                        kind.push(0);
                    }
                    changed += 1;
                }
            }
        }
        let (old, new) = pair.ok_or("stage outside seam")?;
        let mut incidence = vec![Vec::new(); lattice.torus.link_count()];
        for (p, path) in plaquettes.iter().enumerate() {
            for (position, &link) in path.links.iter().enumerate() {
                if path.links[..position].contains(&link) {
                    return Err("repeated link".into());
                }
                incidence[link].push((p, position));
            }
        }
        lattice.plaquettes = plaquettes;
        lattice.kind = kind;
        lattice.incidence = incidence;
        Ok((lattice, old, new))
    }
}
