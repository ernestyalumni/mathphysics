//! YM-W4: forests of fixed links compatible with the block variables of the factor-two
//! straight-path map on the four-dimensional lattice.
//!
//! Links are (x, mu); two links are partners if they share a plaquette. A set F of links is
//! fixed to the identity by a gauge transformation. Conditions (registration of YM-W4):
//!   (C1) F contains exactly one link of every coarse path {(2y, nu), (2y + e_nu, nu)};
//!   (C2) every plaquette contains a link of F;
//!   (C3) F has no cycle in Z^4;
//!   (C4) F is periodic with finite trees, each with at most one coarse site (a forest of
//!        the quotient graph of the period cell).
//! K(F) is the largest number of free partners of a free link.
//!
//! Part A: in the period-two cell, all sets with exactly one link in every plaquette; which
//! have no cycle in Z^4; which satisfy (C1). Also the local fact behind claim 1, in the cells
//! of period two and four. Part B: a forest with (C1), (C4) and K = 14 at period two, by local
//! search, verified on a torus of side four by direct construction; K = 13 is tried as a
//! control. Part C: the same search at period four for K <= 13, with a time budget; not
//! exhaustive.

use std::time::Instant;

const PLANES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

struct Checks {
    passed: usize,
    failed: usize,
}

impl Checks {
    fn tag(&mut self, ok: bool) -> &'static str {
        if ok {
            self.passed += 1;
            "[pass]"
        } else {
            self.failed += 1;
            "[FAIL]"
        }
    }
}

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// The lattice of side `side` with periodic identification: sites, links, plaquettes.
struct Cell {
    side: usize,
    sites: usize,
    plaquette_links: Vec<[usize; 4]>,
    partners: Vec<[usize; 18]>,
    coarse: Vec<bool>,
    /// (first link, second link) of every coarse path.
    paths: Vec<(usize, usize)>,
    on_path: Vec<bool>,
}

impl Cell {
    fn coordinates(&self, site: usize) -> [usize; 4] {
        let mut c = [0usize; 4];
        let mut rest = site;
        for item in c.iter_mut() {
            *item = rest % self.side;
            rest /= self.side;
        }
        c
    }

    fn shift(&self, site: usize, direction: usize, steps: i64) -> usize {
        let mut c = self.coordinates(site);
        c[direction] = (c[direction] as i64 + steps).rem_euclid(self.side as i64) as usize;
        c[0] + self.side * (c[1] + self.side * (c[2] + self.side * c[3]))
    }

    fn new(side: usize) -> Cell {
        let sites = side.pow(4);
        let mut cell = Cell {
            side,
            sites,
            plaquette_links: Vec::new(),
            partners: Vec::new(),
            coarse: Vec::new(),
            paths: Vec::new(),
            on_path: vec![false; 4 * sites],
        };
        let mut of_link: Vec<Vec<usize>> = vec![Vec::new(); 4 * sites];
        for site in 0..sites {
            for &(a, b) in PLANES.iter() {
                let links = [
                    4 * site + a,
                    4 * cell.shift(site, a, 1) + b,
                    4 * cell.shift(site, b, 1) + a,
                    4 * site + b,
                ];
                for &l in &links {
                    of_link[l].push(cell.plaquette_links.len());
                }
                cell.plaquette_links.push(links);
            }
        }
        for l in 0..4 * sites {
            assert_eq!(of_link[l].len(), 6, "a link lies in six plaquettes");
            let mut list = [0usize; 18];
            let mut k = 0;
            for &q in &of_link[l] {
                for &m in &cell.plaquette_links[q] {
                    if m != l {
                        list[k] = m;
                        k += 1;
                    }
                }
            }
            assert_eq!(k, 18);
            cell.partners.push(list);
        }
        for site in 0..sites {
            let c = cell.coordinates(site);
            let is_coarse = c.iter().all(|&v| v % 2 == 0);
            cell.coarse.push(is_coarse);
            if is_coarse {
                for nu in 0..4 {
                    let first = 4 * site + nu;
                    let second = 4 * cell.shift(site, nu, 1) + nu;
                    cell.paths.push((first, second));
                    cell.on_path[first] = true;
                    cell.on_path[second] = true;
                }
            }
        }
        cell
    }

    fn name(&self, link: usize) -> String {
        let c = self.coordinates(link / 4);
        format!("({},{},{},{};{})", c[0], c[1], c[2], c[3], link % 4)
    }
}

fn find(parent: &mut [usize], mut v: usize) -> usize {
    while parent[v] != v {
        parent[v] = parent[parent[v]];
        v = parent[v];
    }
    v
}

/// True if F is a forest of the periodic cell with at most one coarse site in every tree.
fn valid_forest(cell: &Cell, in_f: &[bool]) -> bool {
    let mut parent: Vec<usize> = (0..cell.sites).collect();
    for l in 0..4 * cell.sites {
        if in_f[l] {
            let a = find(&mut parent, l / 4);
            let b = find(&mut parent, cell.shift(l / 4, l % 4, 1));
            if a == b {
                return false;
            }
            parent[a] = b;
        }
    }
    let mut count = vec![0usize; cell.sites];
    for site in 0..cell.sites {
        if cell.coarse[site] {
            let root = find(&mut parent, site);
            count[root] += 1;
            if count[root] > 1 {
                return false;
            }
        }
    }
    true
}

/// Rank of integer vectors of length four (fraction-free elimination).
fn rank(mut rows: Vec<[i64; 4]>) -> usize {
    let mut r = 0usize;
    for column in 0..4 {
        if let Some(pivot) = (r..rows.len()).find(|&i| rows[i][column] != 0) {
            rows.swap(r, pivot);
            for i in 0..rows.len() {
                if i != r && rows[i][column] != 0 {
                    let (a, b) = (rows[r][column], rows[i][column]);
                    for k in 0..4 {
                        rows[i][k] = rows[i][k] * a - rows[r][k] * b;
                    }
                }
            }
            r += 1;
        }
    }
    r
}

/// True if the periodic set F has no cycle in Z^4: on every component of the quotient graph
/// the winding vectors of the independent cycles are linearly independent.
fn acyclic_in_z4(cell: &Cell, in_f: &[bool]) -> bool {
    let mut potential: Vec<Option<[i64; 4]>> = vec![None; cell.sites];
    let mut adjacency: Vec<Vec<(usize, [i64; 4], usize)>> = vec![Vec::new(); cell.sites];
    for l in 0..4 * cell.sites {
        if in_f[l] {
            let from = l / 4;
            let to = cell.shift(from, l % 4, 1);
            let mut winding = [0i64; 4];
            if cell.coordinates(from)[l % 4] == cell.side - 1 {
                winding[l % 4] = 1;
            }
            adjacency[from].push((to, winding, l));
            let mut back = winding;
            back[l % 4] = -back[l % 4];
            adjacency[to].push((from, back, l));
        }
    }
    for start in 0..cell.sites {
        if potential[start].is_some() {
            continue;
        }
        potential[start] = Some([0; 4]);
        let mut stack = vec![(start, usize::MAX)];
        let mut cycles: Vec<[i64; 4]> = Vec::new();
        let mut used = std::collections::BTreeSet::new();
        while let Some((v, via)) = stack.pop() {
            let pv = potential[v].unwrap();
            for &(w, winding, link) in &adjacency[v] {
                if link == via {
                    continue;
                }
                let mut target = pv;
                for k in 0..4 {
                    target[k] += winding[k];
                }
                match potential[w] {
                    None => {
                        potential[w] = Some(target);
                        used.insert(link);
                        stack.push((w, link));
                    }
                    Some(pw) => {
                        if used.insert(link) {
                            let mut cycle = [0i64; 4];
                            for k in 0..4 {
                                cycle[k] = target[k] - pw[k];
                            }
                            cycles.push(cycle);
                        }
                    }
                }
            }
        }
        if cycles.len() > 4 || rank(cycles.clone()) < cycles.len() {
            return false;
        }
    }
    true
}

/// All sets with exactly one link in every plaquette of the cell (exact covers).
fn exact_covers(cell: &Cell) -> Vec<Vec<bool>> {
    let plaquettes = cell.plaquette_links.len();
    let mut of_link: Vec<Vec<usize>> = vec![Vec::new(); 4 * cell.sites];
    for (q, links) in cell.plaquette_links.iter().enumerate() {
        for &l in links {
            of_link[l].push(q);
        }
    }
    let mut covered = vec![false; plaquettes];
    let mut in_f = vec![false; 4 * cell.sites];
    let mut found = Vec::new();
    fn recurse(
        cell: &Cell,
        of_link: &[Vec<usize>],
        covered: &mut Vec<bool>,
        in_f: &mut Vec<bool>,
        found: &mut Vec<Vec<bool>>,
    ) {
        let mut best: Option<(usize, Vec<usize>)> = None;
        for q in 0..covered.len() {
            if covered[q] {
                continue;
            }
            let candidates: Vec<usize> = cell.plaquette_links[q]
                .iter()
                .cloned()
                .filter(|&l| of_link[l].iter().all(|&r| !covered[r]))
                .collect();
            if candidates.is_empty() {
                return;
            }
            if best.as_ref().map_or(true, |b| candidates.len() < b.1.len()) {
                best = Some((q, candidates));
            }
        }
        match best {
            None => found.push(in_f.clone()),
            Some((_, candidates)) => {
                for l in candidates {
                    in_f[l] = true;
                    for &r in &of_link[l] {
                        covered[r] = true;
                    }
                    recurse(cell, of_link, covered, in_f, found);
                    for &r in &of_link[l] {
                        covered[r] = false;
                    }
                    in_f[l] = false;
                }
            }
        }
    }
    recurse(cell, &of_link, &mut covered, &mut in_f, &mut found);
    found
}

fn satisfies_paths(cell: &Cell, in_f: &[bool]) -> bool {
    cell.paths.iter().all(|&(a, b)| in_f[a] != in_f[b])
}

/// Number of free partners of every free link, and the largest.
fn partner_counts(cell: &Cell, in_f: &[bool]) -> (Vec<usize>, usize) {
    let mut counts = vec![0usize; 4 * cell.sites];
    let mut largest = 0;
    for l in 0..4 * cell.sites {
        if !in_f[l] {
            counts[l] = cell.partners[l].iter().filter(|&&m| !in_f[m]).count();
            largest = largest.max(counts[l]);
        }
    }
    (counts, largest)
}

/// Local search for a forest with (C1), (C4) and at most `target` free partners per free link.
fn search(cell: &Cell, target: usize, seed: u64, budget_seconds: f64) -> Option<Vec<bool>> {
    let start = Instant::now();
    let links = 4 * cell.sites;
    let mut rng = Rng(seed);
    let free_candidates: Vec<usize> = (0..links).filter(|&l| !cell.on_path[l]).collect();
    let mut restart = 0u64;
    while start.elapsed().as_secs_f64() < budget_seconds {
        restart += 1;
        let mut in_f = vec![false; links];
        // A marking, redrawn until it is a valid forest.
        loop {
            for l in 0..links {
                in_f[l] = false;
            }
            for &(a, b) in &cell.paths {
                if rng.below(2) == 0 {
                    in_f[a] = true;
                } else {
                    in_f[b] = true;
                }
            }
            if valid_forest(cell, &in_f) {
                break;
            }
        }
        let cost = |in_f: &[bool]| -> usize {
            let mut total = 0usize;
            for l in 0..links {
                if !in_f[l] {
                    let free = cell.partners[l].iter().filter(|&&m| !in_f[m]).count();
                    total += free.saturating_sub(target);
                }
            }
            total
        };
        // Incremental cost: contribution of the links touched by a change.
        let local = |in_f: &[bool], touched: &[usize]| -> usize {
            let mut total = 0usize;
            for &l in touched {
                if !in_f[l] {
                    let free = cell.partners[l].iter().filter(|&&m| !in_f[m]).count();
                    total += free.saturating_sub(target);
                }
            }
            total
        };
        let touched_by = |changed: &[usize]| -> Vec<usize> {
            let mut touched: Vec<usize> = Vec::with_capacity(40);
            for &l in changed {
                touched.push(l);
                touched.extend_from_slice(&cell.partners[l]);
            }
            touched.sort_unstable();
            touched.dedup();
            touched
        };
        let mut current = cost(&in_f);
        let steps = 400 * links;
        for step in 0..steps {
            if current == 0 {
                break;
            }
            let temperature = 1.5 * (1.0 - step as f64 / steps as f64) + 0.05;
            let kind = rng.below(10);
            let changed: Vec<usize> = if kind < 4 {
                // Add a free link off the paths.
                let g = free_candidates[rng.below(free_candidates.len())];
                if in_f[g] {
                    continue;
                }
                vec![g]
            } else if kind < 5 {
                // Remove a fixed link off the paths.
                let g = free_candidates[rng.below(free_candidates.len())];
                if !in_f[g] {
                    continue;
                }
                vec![g]
            } else if kind < 7 {
                // Move the fixed link of a path to its other link.
                let (a, b) = cell.paths[rng.below(cell.paths.len())];
                vec![a, b]
            } else {
                // Exchange a fixed link off the paths for a free one.
                let f = free_candidates[rng.below(free_candidates.len())];
                let g = free_candidates[rng.below(free_candidates.len())];
                if !in_f[f] || in_f[g] {
                    continue;
                }
                vec![f, g]
            };
            let touched = touched_by(&changed);
            let before = local(&in_f, &touched);
            for &l in &changed {
                in_f[l] = !in_f[l];
            }
            let adds = changed.iter().any(|&l| in_f[l]);
            if adds && !valid_forest(cell, &in_f) {
                for &l in &changed {
                    in_f[l] = !in_f[l];
                }
                continue;
            }
            let after = local(&in_f, &touched);
            let accept = after <= before
                || rng.uniform() < (-((after - before) as f64) / temperature).exp();
            if accept {
                current = current + after - before;
            } else {
                for &l in &changed {
                    in_f[l] = !in_f[l];
                }
            }
            if step % 4096 == 0 && start.elapsed().as_secs_f64() >= budget_seconds {
                break;
            }
        }
        if current == 0 && cost(&in_f) == 0 {
            eprintln!("  found at restart {restart}");
            return Some(in_f);
        }
    }
    None
}

/// Exhaustive backtracking in the period-two cell for one marking: decides every link off the
/// paths as fixed or free, keeping F a forest of the quotient graph, and prunes when a free
/// link can no longer reach `need` fixed partners (counted with multiplicity).
struct Backtrack<'a> {
    cell: &'a Cell,
    need: usize,
    order: Vec<usize>,
    /// 0 undecided, 1 fixed, 2 free.
    status: Vec<u8>,
    component: Vec<usize>,
    fixed: Vec<usize>,
    undecided: Vec<usize>,
    fixed_links: usize,
    nodes: u64,
    deadline: Instant,
    timed_out: bool,
    solution: Option<Vec<bool>>,
}

impl<'a> Backtrack<'a> {
    fn new(cell: &'a Cell, target: usize, deadline: Instant) -> Backtrack<'a> {
        let links = 4 * cell.sites;
        let mut order: Vec<usize> = (0..links).filter(|&l| !cell.on_path[l]).collect();
        order.sort_by_key(|&l| {
            let weight: usize = cell.coordinates(l / 4).iter().sum();
            (weight, l)
        });
        Backtrack {
            cell,
            need: 18 - target,
            order,
            status: vec![0; links],
            component: (0..cell.sites).collect(),
            fixed: vec![0; links],
            undecided: vec![18; links],
            fixed_links: 0,
            nodes: 0,
            deadline,
            timed_out: false,
            solution: None,
        }
    }

    /// Makes the link fixed. Returns false, without change, if it would close a cycle.
    fn fix(&mut self, l: usize) -> bool {
        let a = self.component[l / 4];
        let b = self.component[self.cell.shift(l / 4, l % 4, 1)];
        if a == b {
            return false;
        }
        for c in self.component.iter_mut() {
            if *c == b {
                *c = a;
            }
        }
        self.status[l] = 1;
        self.fixed_links += 1;
        for &m in &self.cell.partners[l] {
            self.fixed[m] += 1;
            self.undecided[m] -= 1;
        }
        true
    }

    fn unfix(&mut self, l: usize, saved: &[usize]) {
        self.component.copy_from_slice(saved);
        self.status[l] = 0;
        self.fixed_links -= 1;
        for &m in &self.cell.partners[l] {
            self.fixed[m] -= 1;
            self.undecided[m] += 1;
        }
    }

    /// Makes the link free. Returns whether every free link can still reach `need`.
    fn free(&mut self, l: usize) -> bool {
        self.status[l] = 2;
        for &m in &self.cell.partners[l] {
            self.undecided[m] -= 1;
        }
        let mut ok = self.fixed[l] + self.undecided[l] >= self.need;
        for &m in &self.cell.partners[l] {
            if self.status[m] == 2 && self.fixed[m] + self.undecided[m] < self.need {
                ok = false;
            }
        }
        ok
    }

    fn unfree(&mut self, l: usize) {
        self.status[l] = 0;
        for &m in &self.cell.partners[l] {
            self.undecided[m] += 1;
        }
    }

    /// Applies a marking (one link of every path fixed, the other free).
    fn mark(&mut self, marking: usize) -> bool {
        let paths = self.cell.paths.clone();
        let mut ok = true;
        for (index, &(first, second)) in paths.iter().enumerate() {
            let (in_f, out) = if (marking >> index) & 1 == 0 { (first, second) } else { (second, first) };
            ok &= self.fix(in_f);
            ok &= self.free(out);
        }
        ok
    }

    fn go(&mut self, depth: usize) -> bool {
        self.nodes += 1;
        if self.nodes % 65536 == 0 && Instant::now() >= self.deadline {
            self.timed_out = true;
        }
        if self.timed_out {
            return true;
        }
        if depth == self.order.len() {
            self.solution = Some(self.status.iter().map(|&s| s == 1).collect());
            return true;
        }
        // A fixed link supplies at most eighteen partner slots; at most (components - 1)
        // further links can be fixed.
        let mut components: Vec<usize> = self.component.clone();
        components.sort_unstable();
        components.dedup();
        let capacity = components.len() - 1;
        let deficit: usize = (0..self.status.len())
            .filter(|&m| self.status[m] == 2)
            .map(|m| self.need.saturating_sub(self.fixed[m]))
            .sum();
        if deficit > 18 * capacity {
            return false;
        }
        let l = self.order[depth];
        let saved = self.component.clone();
        if self.fix(l) {
            if self.go(depth + 1) {
                return true;
            }
            self.unfix(l, &saved);
        }
        let ok = self.free(l);
        if ok && self.go(depth + 1) {
            return true;
        }
        self.unfree(l);
        false
    }
}

/// Exhaustive search at period two over the given markings. Returns (a forest if one exists,
/// whether the search was completed, nodes visited).
fn exhaustive(cell: &Cell, target: usize, markings: &[usize], budget_seconds: f64) -> (Option<Vec<bool>>, bool, u64) {
    let deadline = Instant::now() + std::time::Duration::from_secs_f64(budget_seconds);
    let mut nodes = 0u64;
    for &marking in markings {
        let mut search = Backtrack::new(cell, target, deadline);
        if search.mark(marking) {
            search.go(0);
        }
        nodes += search.nodes;
        if search.timed_out {
            return (None, false, nodes);
        }
        if search.solution.is_some() {
            return (search.solution, true, nodes);
        }
    }
    (None, true, nodes)
}

/// Independent verification on a torus of side twice the period: forest, one link per path,
/// one coarse site per tree, and the partner counts of all links, from the definitions.
fn verify(period: &Cell, in_f_cell: &[bool]) -> (bool, usize, Vec<usize>) {
    let big = Cell::new(2 * period.side);
    let mut in_f = vec![false; 4 * big.sites];
    for l in 0..4 * big.sites {
        let c = big.coordinates(l / 4);
        let small = (c[0] % period.side)
            + period.side * ((c[1] % period.side) + period.side * ((c[2] % period.side) + period.side * (c[3] % period.side)));
        in_f[l] = in_f_cell[4 * small + l % 4];
    }
    let ok = valid_forest(&big, &in_f) && satisfies_paths(&big, &in_f);
    let (counts, largest) = partner_counts(&big, &in_f);
    let mut histogram = vec![0usize; 19];
    for l in 0..4 * big.sites {
        if !in_f[l] {
            histogram[counts[l]] += 1;
        }
    }
    (ok, largest, histogram)
}

fn spectral_radius(cell: &Cell, in_f: &[bool]) -> f64 {
    let links = 4 * cell.sites;
    let mut v: Vec<f64> = (0..links).map(|l| if in_f[l] { 0.0 } else { 1.0 }).collect();
    let mut value = 0.0;
    for _ in 0..5000 {
        let mut w = vec![0.0; links];
        for l in 0..links {
            if !in_f[l] {
                // Shifted by one so that a bipartite structure does not prevent convergence.
                w[l] = v[l];
                for &m in &cell.partners[l] {
                    if !in_f[m] {
                        w[l] += v[m];
                    }
                }
            }
        }
        let norm: f64 = w.iter().map(|x| x * x).sum::<f64>().sqrt();
        value = norm / v.iter().map(|x| x * x).sum::<f64>().sqrt();
        for x in w.iter_mut() {
            *x /= norm;
        }
        v = w;
    }
    value - 1.0
}

fn main() {
    let start = Instant::now();
    let mut checks = Checks { passed: 0, failed: 0 };
    println!("YM-W4: forests of fixed links and the block variables");
    println!();

    println!("## A. Exactly one fixed link in every plaquette");
    for side in [2usize, 4] {
        let cell = Cell::new(side);
        // Claim 1: at a coarse site the four first links are pairwise partners, and so are
        // the four second links that end there.
        let mut all = true;
        for site in 0..cell.sites {
            if !cell.coarse[site] {
                continue;
            }
            for mu in 0..4 {
                for nu in (mu + 1)..4 {
                    let first = (4 * site + mu, 4 * site + nu);
                    let second = (4 * cell.shift(site, mu, -1) + mu, 4 * cell.shift(site, nu, -1) + nu);
                    if !cell.partners[first.0].contains(&first.1) || !cell.partners[second.0].contains(&second.1) {
                        all = false;
                    }
                }
            }
        }
        println!(
            "  {} period {side}: at every coarse site the four first links are pairwise partners, and so are the four second links ending there ({} coarse sites, {} paths)",
            checks.tag(all),
            cell.coarse.iter().filter(|&&c| c).count(),
            cell.paths.len()
        );
    }
    let two = Cell::new(2);
    let covers = exact_covers(&two);
    let acyclic = covers.iter().filter(|f| acyclic_in_z4(&two, f)).count();
    let direction_fields = covers
        .iter()
        .filter(|f| (0..two.sites).all(|s| (0..4).filter(|&mu| f[4 * s + mu]).count() == 1))
        .count();
    let acyclic_fields = covers
        .iter()
        .filter(|f| acyclic_in_z4(&two, f) && (0..two.sites).all(|s| (0..4).filter(|&mu| f[4 * s + mu]).count() == 1))
        .count();
    let with_paths = covers.iter().filter(|f| satisfies_paths(&two, f)).count();
    let at_most_one_path_link = covers
        .iter()
        .map(|f| two.paths.iter().filter(|&&(a, b)| f[a] != f[b]).count())
        .max()
        .unwrap_or(0);
    println!(
        "  period 2: {} sets with exactly one link in every plaquette; {} without a cycle in Z^4; {} with one outgoing link at every site, of which {} without a cycle; {} satisfy (C1); the largest number of the four paths served by one of them is {}",
        covers.len(),
        acyclic,
        direction_fields,
        acyclic_fields,
        with_paths,
        at_most_one_path_link
    );
    println!("  {} none of them satisfies (C1)", checks.tag(with_paths == 0));
    println!("  {} at most two of the four paths are served (claim 1)", checks.tag(at_most_one_path_link <= 2));
    println!();

    println!("## B. Period two: the least number of free partners under (C1) and (C4)");
    let all_markings: Vec<usize> = (0..16).collect();
    let mut best: Option<(usize, Vec<bool>)> = None;
    let mut certified = true;
    for target in 13..=18usize {
        let (found, complete, nodes) = exhaustive(&two, target, &all_markings, 240.0);
        match (&found, complete) {
            (Some(_), _) => println!("  K <= {target}: a forest exists (backtracking, {nodes} nodes)"),
            (None, true) => {
                if target == 13 {
                    println!(
                        "  {} K <= 13: no forest, by exhaustive backtracking over the 16 markings ({nodes} nodes); this is claim 3",
                        checks.tag(true)
                    );
                } else {
                    println!("  K <= {target}: no forest, by exhaustive backtracking over the 16 markings ({nodes} nodes)");
                }
            }
            (None, false) => {
                certified = false;
                println!("  K <= {target}: backtracking stopped at its time limit after {nodes} nodes; not decided by it");
            }
        }
        if let Some(f) = found {
            best = Some((target, f));
            break;
        }
        if !complete {
            if let Some(f) = search(&two, target, 0x51A7_0002 + target as u64, 60.0) {
                println!("  K <= {target}: a forest is found by local search");
                best = Some((target, f));
                break;
            }
            println!("  K <= {target}: local search finds none in 60 s");
        }
    }
    let period_two_best = best.as_ref().map_or(18, |b| b.0);
    if let Some((target, in_f)) = &best {
        let fixed: Vec<String> = (0..4 * two.sites).filter(|&l| in_f[l]).map(|l| two.name(l)).collect();
        println!(
            "  least K at period two: {target}{}; forest with {} fixed link classes (x; direction): {}",
            if certified { " (smaller values excluded exhaustively)" } else { " (smaller values not all excluded)" },
            fixed.len(),
            fixed.join(" ")
        );
        let (ok, largest, histogram) = verify(&two, in_f);
        let shown: Vec<String> = histogram
            .iter()
            .enumerate()
            .filter(|(_, &n)| n > 0)
            .map(|(k, n)| format!("{k}: {n}"))
            .collect();
        println!(
            "  {} verified on the torus of side 4: forest, one fixed link on every coarse path, at most one coarse site per tree; largest number of free partners {}; free links by number of free partners: {}",
            checks.tag(ok && largest == *target),
            largest,
            shown.join(", ")
        );
        let covered = two
            .plaquette_links
            .iter()
            .map(|links| links.iter().filter(|&&l| in_f[l]).count())
            .fold([0usize; 5], |mut acc, k| {
                acc[k] += 1;
                acc
            });
        let radius = spectral_radius(&two, in_f);
        println!(
            "  plaquette classes by number of fixed links (0, 1, 2, 3, 4): {:?}; spectral radius of the free-partner graph {:.4}; 4/K = {:.4}, 4/radius = {:.4}",
            covered,
            radius,
            4.0 / *target as f64,
            4.0 / radius
        );
    }
    println!();

    println!("## C. Period four: local search below the period-two value (not exhaustive)");
    let four = Cell::new(4);
    let mut period_four_best = period_two_best;
    for target in (13..period_two_best).rev() {
        let budget = if target == 13 { 600.0 } else { 300.0 };
        match search(&four, target, 0x51A7_0100 + target as u64, budget) {
            None => println!("  K <= {target}: no forest found in {budget:.0} s"),
            Some(in_f) => {
                let (ok, largest, histogram) = verify(&four, &in_f);
                let shown: Vec<String> = histogram
                    .iter()
                    .enumerate()
                    .filter(|(_, &n)| n > 0)
                    .map(|(k, n)| format!("{k}: {n}"))
                    .collect();
                println!(
                    "  K <= {target}: FOUND a forest at period four with {} fixed link classes; {} verified on the torus of side 8: largest number of free partners {}; free links by number of free partners: {}; spectral radius {:.4}",
                    in_f.iter().filter(|&&b| b).count(),
                    checks.tag(ok && largest <= target),
                    largest,
                    shown.join(", "),
                    spectral_radius(&four, &in_f)
                );
                let fixed: Vec<String> = (0..4 * four.sites).filter(|&l| in_f[l]).map(|l| four.name(l)).collect();
                println!("  fixed link classes: {}", fixed.join(" "));
                period_four_best = period_four_best.min(largest);
            }
        }
    }
    println!(
        "  best counts: period two {period_two_best}, period four {period_four_best}; ranges beta < {:.4} and beta < {:.4}",
        4.0 / period_two_best as f64,
        4.0 / period_four_best as f64
    );
    println!();
    println!("Summary: {} passed, {} failed; wall time {:.0} s", checks.passed, checks.failed, start.elapsed().as_secs_f64());
    if checks.failed > 0 {
        std::process::exit(1);
    }
}
