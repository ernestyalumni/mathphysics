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
//!   (C4') F is periodic without cycles and each tree has at most one coarse site; a tree
//!        without a coarse site may be infinite.
//! K(F) is the largest number of free partners of a free link. K'(F) is the same count
//! when the block variables are conditioned on: the free link of every coarse path is then
//! frozen, and only links that are neither fixed nor on a path are counted.
//!
//! Without an argument (the first registration):
//!   A. In the period-two cell, all sets with exactly one link in every plaquette; which
//!      have no cycle in Z^4; which satisfy (C1). Also the local fact behind claim 1.
//!   B. The least K at period two under (C1) and (C4), by backtracking without propagation
//!      (240 s for each value), with a local search where that does not finish.
//!   C. Local search at period four below the period-two value; not exhaustive.
//! With the argument `covers`: part A only.
//! With `addendum` (first addendum): D, the least K at period two by an exhaustive search
//!   with propagation; E, the least K' at period two by the same search, and a local search
//!   at period four.
//! With `wider` (second addendum): F, both counts at period two in the class (C4').
//! With `checks`: G, a random part of a known set is imposed and the search must complete
//!   it; H, K <= 14 under (C4) by the backtracking of part B with a longer limit.
//! With `calibrate`: I, the local search on values known to be attained.
//! Every set reported is verified from the definitions on a torus of twice the period.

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

/// True if the periodic set F has no cycle in Z^4: every component of the quotient graph has
/// at most one independent cycle, and that cycle has non-zero winding. (Two independent
/// cycles in one component give a commutator of winding zero, hence a cycle in Z^4.) With
/// `trees_rule`, in addition every tree of Z^4 contains at most one coarse site: a component
/// with a coarse site class has no cycle and no second coarse site class.
fn acyclic_in_z4(cell: &Cell, in_f: &[bool], trees_rule: bool) -> bool {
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
        let mut coarse_here = usize::from(cell.coarse[start]);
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
                        coarse_here += usize::from(cell.coarse[w]);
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
        if cycles.len() > 1 || (cycles.len() == 1 && cycles[0] == [0; 4]) {
            return false;
        }
        if trees_rule && (coarse_here > 1 || (coarse_here == 1 && !cycles.is_empty())) {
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

/// A link is dynamic if it is free and, when the block variables are conditioned on, not on
/// a coarse path (under (C1) a path link is fixed or marked, and a marked link is frozen).
fn dynamic(cell: &Cell, in_f: &[bool], conditioned: bool, link: usize) -> bool {
    !in_f[link] && !(conditioned && cell.on_path[link])
}

/// Number of dynamic partners of every dynamic link, and the largest. With
/// `conditioned == false` this is the number of free partners of a free link.
fn partner_counts(cell: &Cell, in_f: &[bool], conditioned: bool) -> (Vec<usize>, usize) {
    let mut counts = vec![0usize; 4 * cell.sites];
    let mut largest = 0;
    for l in 0..4 * cell.sites {
        if dynamic(cell, in_f, conditioned, l) {
            counts[l] = cell.partners[l].iter().filter(|&&m| dynamic(cell, in_f, conditioned, m)).count();
            largest = largest.max(counts[l]);
        }
    }
    (counts, largest)
}

/// Local search for a forest with (C1), (C4) and at most `target` dynamic partners per
/// dynamic link.
fn search(cell: &Cell, target: usize, seed: u64, budget_seconds: f64, conditioned: bool) -> Option<Vec<bool>> {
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
                if dynamic(cell, in_f, conditioned, l) {
                    let free = cell.partners[l].iter().filter(|&&m| dynamic(cell, in_f, conditioned, m)).count();
                    total += free.saturating_sub(target);
                }
            }
            total
        };
        // Incremental cost: contribution of the links touched by a change.
        let local = |in_f: &[bool], touched: &[usize]| -> usize {
            let mut total = 0usize;
            for &l in touched {
                if dynamic(cell, in_f, conditioned, l) {
                    let free = cell.partners[l].iter().filter(|&&m| dynamic(cell, in_f, conditioned, m)).count();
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
fn verify(period: &Cell, in_f_cell: &[bool], conditioned: bool) -> (bool, usize, Vec<usize>) {
    verify_in_class(period, in_f_cell, conditioned, false)
}

/// The same with the class as a parameter. In the wider class (C4') the set is not a forest
/// of a torus; the condition is checked on the components of the period cell instead.
fn verify_in_class(period: &Cell, in_f_cell: &[bool], conditioned: bool, wider: bool) -> (bool, usize, Vec<usize>) {
    let big = Cell::new(2 * period.side);
    let mut in_f = vec![false; 4 * big.sites];
    for l in 0..4 * big.sites {
        let c = big.coordinates(l / 4);
        let small = (c[0] % period.side)
            + period.side * ((c[1] % period.side) + period.side * ((c[2] % period.side) + period.side * (c[3] % period.side)));
        in_f[l] = in_f_cell[4 * small + l % 4];
    }
    let in_class = if wider { acyclic_in_z4(period, in_f_cell, true) } else { valid_forest(&big, &in_f) };
    let ok = in_class && satisfies_paths(&big, &in_f);
    let (counts, largest) = partner_counts(&big, &in_f, conditioned);
    let mut histogram = vec![0usize; 19];
    for l in 0..4 * big.sites {
        if dynamic(&big, &in_f, conditioned, l) {
            histogram[counts[l]] += 1;
        }
    }
    (ok, largest, histogram)
}

fn spectral_radius(cell: &Cell, in_f: &[bool], conditioned: bool) -> f64 {
    let links = 4 * cell.sites;
    let mut v: Vec<f64> = (0..links).map(|l| if dynamic(cell, in_f, conditioned, l) { 1.0 } else { 0.0 }).collect();
    let mut value = 0.0;
    for _ in 0..5000 {
        let mut w = vec![0.0; links];
        for l in 0..links {
            if dynamic(cell, in_f, conditioned, l) {
                // Shifted by one so that a bipartite structure does not prevent convergence.
                w[l] = v[l];
                for &m in &cell.partners[l] {
                    if dynamic(cell, in_f, conditioned, m) {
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

/// A partial assignment in the period-two cell (64 link classes, 16 site classes).
#[derive(Clone, Copy)]
struct Position {
    /// 0 undecided, 1 fixed, 2 free.
    status: [u8; 64],
    /// Partners that are inert (fixed, or marked when the block variables are conditioned
    /// on), with multiplicity.
    inert: [u8; 64],
    undecided: [u8; 64],
    component: [u8; 16],
    /// Position of the lift of a site class relative to its component, in periods.
    potential: [[i8; 4]; 16],
    /// By component label: the component has a cycle (of non-zero winding); it contains the
    /// coarse site class.
    cyclic: [bool; 16],
    coarse: [bool; 16],
    fixed_links: u8,
}

/// Exhaustive search with propagation in the period-two cell. A free link that is not exempt
/// needs at least `need` inert partners. In the conditioned count the marked links are inert
/// and exempt. With `lines`, a component without the coarse site class may have one cycle of
/// non-zero winding (an infinite tree in Z^4); otherwise F is a forest of the cell.
struct Propagation<'a> {
    cell: &'a Cell,
    need: u8,
    lines: bool,
    other: [u8; 64],
    winding: [[i8; 4]; 64],
    exempt: [bool; 64],
    nodes: u64,
    deadline: Instant,
    timed_out: bool,
    solution: Option<Vec<bool>>,
}

impl<'a> Propagation<'a> {
    /// Whether the link can be fixed in this position.
    fn can_fix(&self, p: &Position, l: usize) -> bool {
        let (from, to) = (l / 4, self.other[l] as usize);
        let (a, b) = (p.component[from] as usize, p.component[to] as usize);
        if a == b {
            self.lines
                && !p.cyclic[a]
                && !p.coarse[a]
                && (0..4).any(|k| p.potential[from][k] + self.winding[l][k] != p.potential[to][k])
        } else {
            !(p.cyclic[a] && (p.cyclic[b] || p.coarse[b])) && !(p.cyclic[b] && p.coarse[a])
        }
    }

    /// Fixes the link. Returns false, without change, if that is not allowed.
    fn fix(&self, p: &mut Position, l: usize) -> bool {
        if !self.can_fix(p, l) {
            return false;
        }
        let (from, to) = (l / 4, self.other[l] as usize);
        let (a, b) = (p.component[from], p.component[to]);
        if a == b {
            p.cyclic[a as usize] = true;
        } else {
            let mut shift = [0i8; 4];
            for k in 0..4 {
                shift[k] = p.potential[from][k] + self.winding[l][k] - p.potential[to][k];
            }
            for site in 0..16 {
                if p.component[site] == b {
                    p.component[site] = a;
                    for k in 0..4 {
                        p.potential[site][k] += shift[k];
                    }
                }
            }
            p.cyclic[a as usize] |= p.cyclic[b as usize];
            p.coarse[a as usize] |= p.coarse[b as usize];
        }
        p.fixed_links += 1;
        p.status[l] = 1;
        for &m in &self.cell.partners[l] {
            p.inert[m] += 1;
            p.undecided[m] -= 1;
        }
        true
    }

    fn free(&self, p: &mut Position, l: usize, inert: bool) {
        p.status[l] = 2;
        for &m in &self.cell.partners[l] {
            p.undecided[m] -= 1;
            if inert {
                p.inert[m] += 1;
            }
        }
    }

    /// Forced decisions, to a fixed point; false if the position has no completion.
    fn propagate(&self, p: &mut Position) -> bool {
        loop {
            let mut changed = false;
            for l in 0..64 {
                if p.status[l] == 2 {
                    if self.exempt[l] {
                        continue;
                    }
                    let reach = p.inert[l] + p.undecided[l];
                    if reach < self.need {
                        return false;
                    }
                    if reach == self.need && p.undecided[l] > 0 {
                        for &m in &self.cell.partners[l] {
                            if p.status[m] == 0 {
                                if !self.fix(p, m) {
                                    return false;
                                }
                                changed = true;
                            }
                        }
                    }
                } else if p.status[l] == 0 {
                    if !self.can_fix(p, l) {
                        self.free(p, l, false);
                        changed = true;
                    } else if p.inert[l] + p.undecided[l] < self.need {
                        if !self.fix(p, l) {
                            return false;
                        }
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
        }
        // What the links that can still be fixed could supply to the free links in deficit.
        // At most fifteen links in all: sixteen site classes, and the component of the coarse
        // class has no cycle.
        let remaining = (15 - p.fixed_links) as usize;
        let needy = |p: &Position, m: usize| p.status[m] == 2 && !self.exempt[m] && p.inert[m] < self.need;
        let deficit: usize = (0..64).filter(|&m| needy(p, m)).map(|m| (self.need - p.inert[m]) as usize).sum();
        if deficit > 0 {
            let mut gains: Vec<usize> = (0..64)
                .filter(|&u| p.status[u] == 0)
                .map(|u| self.cell.partners[u].iter().filter(|&&m| needy(p, m)).count())
                .collect();
            gains.sort_unstable_by(|a, b| b.cmp(a));
            let supply: usize = gains.iter().take(remaining).sum();
            if supply < deficit {
                return false;
            }
        }
        true
    }

    /// Returns true to stop: a solution was found or the time limit was reached.
    fn go(&mut self, p: &Position) -> bool {
        self.nodes += 1;
        if self.nodes % 4096 == 0 && Instant::now() >= self.deadline {
            self.timed_out = true;
        }
        if self.timed_out {
            return true;
        }
        // The most constrained link: a free link in deficit or an undecided link.
        let mut best: Option<(u8, usize)> = None;
        for l in 0..64 {
            let in_deficit = p.status[l] == 2 && !self.exempt[l] && p.inert[l] < self.need;
            if in_deficit || p.status[l] == 0 {
                let slack = p.inert[l] + p.undecided[l] - self.need;
                if best.map_or(true, |b| slack < b.0) {
                    best = Some((slack, l));
                }
            }
        }
        let Some((_, l)) = best else {
            self.solution = Some(p.status.iter().map(|&s| s == 1).collect());
            return true;
        };
        let u = if p.status[l] == 0 {
            l
        } else {
            self.cell.partners[l].iter().cloned().find(|&m| p.status[m] == 0).expect("a link in deficit has an undecided partner")
        };
        let mut q = *p;
        if self.fix(&mut q, u) && self.propagate(&mut q) && self.go(&q) {
            return true;
        }
        let mut q = *p;
        self.free(&mut q, u, false);
        if self.propagate(&mut q) && self.go(&q) {
            return true;
        }
        false
    }
}

/// The solver for one marking of the period-two cell and the position after the marking is
/// applied; the last entry is false if the marking itself is not allowed.
fn prepare<'a>(
    cell: &'a Cell,
    target: usize,
    conditioned: bool,
    lines: bool,
    marking: usize,
    deadline: Instant,
) -> (Propagation<'a>, Position, bool) {
    assert_eq!(cell.sites, 16, "written for the period-two cell");
    let mut other = [0u8; 64];
    let mut winding = [[0i8; 4]; 64];
    for l in 0..64 {
        other[l] = cell.shift(l / 4, l % 4, 1) as u8;
        if cell.coordinates(l / 4)[l % 4] == cell.side - 1 {
            winding[l][l % 4] = 1;
        }
    }
    let mut coarse = [false; 16];
    for (site, item) in coarse.iter_mut().enumerate() {
        *item = cell.coarse[site];
    }
    let mut solver = Propagation {
        cell,
        need: (18 - target) as u8,
        lines,
        other,
        winding,
        exempt: [false; 64],
        nodes: 0,
        deadline,
        timed_out: false,
        solution: None,
    };
    let mut p = Position {
        status: [0; 64],
        inert: [0; 64],
        undecided: [18; 64],
        component: std::array::from_fn(|i| i as u8),
        potential: [[0; 4]; 16],
        cyclic: [false; 16],
        coarse,
        fixed_links: 0,
    };
    let mut ok = true;
    for (index, &(first, second)) in cell.paths.iter().enumerate() {
        let (in_f, out) = if (marking >> index) & 1 == 0 { (first, second) } else { (second, first) };
        ok &= solver.fix(&mut p, in_f);
        if conditioned {
            solver.exempt[out] = true;
        }
        solver.free(&mut p, out, conditioned);
    }
    (solver, p, ok)
}

/// Exhaustive search with propagation over the given markings of the period-two cell.
/// Returns (a forest if one exists, whether the search was completed, nodes visited).
fn exhaustive_propagating(
    cell: &Cell,
    target: usize,
    conditioned: bool,
    lines: bool,
    markings: &[usize],
    budget_seconds: f64,
) -> (Option<Vec<bool>>, bool, u64) {
    let deadline = Instant::now() + std::time::Duration::from_secs_f64(budget_seconds);
    let mut nodes = 0u64;
    for &marking in markings {
        let (mut solver, mut p, ok) = prepare(cell, target, conditioned, lines, marking, deadline);
        if ok && solver.propagate(&mut p) {
            solver.go(&p);
        }
        nodes += solver.nodes;
        if solver.timed_out {
            return (None, false, nodes);
        }
        if solver.solution.is_some() {
            return (solver.solution, true, nodes);
        }
    }
    (None, true, nodes)
}

/// Soundness test of the propagation. A random part of a known solution is imposed; the
/// search must then find a completion. Returns (trials that end with a verified solution,
/// trials wrongly refuted, trials that end with a set that fails verification, timeouts).
fn injection_test(
    cell: &Cell,
    solution: &[bool],
    target: usize,
    conditioned: bool,
    lines: bool,
    rng: &mut Rng,
    trials: usize,
) -> (usize, usize, usize, usize) {
    let mut marking = 0usize;
    for (index, &(first, _)) in cell.paths.iter().enumerate() {
        if !solution[first] {
            marking |= 1 << index;
        }
    }
    let (mut good, mut refuted, mut invalid, mut timeouts) = (0, 0, 0, 0);
    for _ in 0..trials {
        let deadline = Instant::now() + std::time::Duration::from_secs_f64(5.0);
        let (mut solver, mut p, mut ok) = prepare(cell, target, conditioned, lines, marking, deadline);
        let quarter = 1 + rng.below(3);
        for l in 0..64 {
            if cell.on_path[l] || rng.below(4) >= quarter {
                continue;
            }
            if solution[l] {
                ok &= solver.fix(&mut p, l);
            } else {
                solver.free(&mut p, l, false);
            }
        }
        if !(ok && solver.propagate(&mut p)) {
            refuted += 1;
            continue;
        }
        solver.go(&p);
        if solver.timed_out {
            timeouts += 1;
        } else if let Some(f) = &solver.solution {
            let (valid, largest, _) = verify_in_class(cell, f, conditioned, lines);
            if valid && largest <= target {
                good += 1;
            } else {
                invalid += 1;
            }
        } else {
            refuted += 1;
        }
    }
    (good, refuted, invalid, timeouts)
}

/// Checks of the propagating search that are independent of its own verdicts.
fn run_checks(checks: &mut Checks) {
    let two = Cell::new(2);
    let all_markings: Vec<usize> = (0..16).collect();
    println!("YM-W4: checks of the exhaustive search with propagation");
    println!();
    println!("## G. A random part of a known set is imposed; the search must complete it");
    let mut rng = Rng(0x51A7_0400);
    for (label, target, conditioned, lines) in [
        ("K <= 15, finite trees", 15usize, false, false),
        ("K' <= 15, finite trees", 15, true, false),
        ("K <= 15, wider class", 15, false, true),
        ("K' <= 14, wider class", 14, true, true),
    ] {
        match exhaustive_propagating(&two, target, conditioned, lines, &all_markings, 600.0).0 {
            None => println!("  {} {label}: no set to start from", checks.tag(false)),
            Some(solution) => {
                let (good, refuted, invalid, timeouts) = injection_test(&two, &solution, target, conditioned, lines, &mut rng, 3000);
                println!(
                    "  {} {label}: 3000 trials, {good} completed and verified, {refuted} wrongly refuted, {invalid} invalid, {timeouts} stopped at 5 s",
                    checks.tag(refuted == 0 && invalid == 0 && good > 0)
                );
            }
        }
    }
    println!();
    println!("## H. K <= 14 with finite trees, by the first backtracking program (no propagation)");
    let (found, complete, nodes) = exhaustive(&two, 14, &all_markings, 3000.0);
    match (&found, complete) {
        (Some(f), _) => {
            let (ok, largest, _) = verify(&two, f, false);
            println!(
                "  {} a forest is found ({nodes} nodes): the two programs disagree; verification {ok}, largest {largest}",
                checks.tag(false)
            );
        }
        (None, true) => println!(
            "  {} no forest; the search over the sixteen markings is complete ({nodes} nodes), in agreement with the search with propagation",
            checks.tag(true)
        ),
        (None, false) => println!("  stopped at the limit of 3000 s after {nodes} nodes; not decided by this program"),
    }
    println!();
}

/// Calibration of the local search on values that are known to be attained (a set of period
/// two is also a set of period four). If it does not find them, its failures below those
/// values say nothing.
fn run_calibration(checks: &mut Checks) {
    println!("YM-W4: calibration of the local search");
    println!();
    println!("## I. Local search on values known to be attained, 120 s each");
    for side in [2usize, 4] {
        let cell = Cell::new(side);
        for (label, conditioned, targets) in [("K", false, [15usize, 16, 17]), ("K'", true, [15, 16, 17])] {
            for target in targets {
                let begin = Instant::now();
                match search(&cell, target, 0x51A7_0500 + (16 * side + target) as u64, 120.0, conditioned) {
                    None => println!("  period {side}, {label} <= {target}: not found in 120 s"),
                    Some(f) => {
                        let (ok, largest, _) = verify(&cell, &f, conditioned);
                        println!(
                            "  {} period {side}, {label} <= {target}: found after {:.1} s, verified, largest {largest}",
                            checks.tag(ok && largest <= target),
                            begin.elapsed().as_secs_f64()
                        );
                    }
                }
            }
        }
    }
    println!();
}

/// The reflection x_nu -> -x_nu about the origin, as a map of links.
fn reflect(cell: &Cell, link: usize, nu: usize) -> usize {
    let site = link / 4;
    let mu = link % 4;
    let c = cell.coordinates(site)[nu] as i64;
    let image = cell.shift(site, nu, -2 * c);
    if mu == nu {
        4 * cell.shift(image, nu, -1) + mu
    } else {
        4 * image + mu
    }
}

fn show(histogram: &[usize]) -> String {
    let shown: Vec<String> = histogram
        .iter()
        .enumerate()
        .filter(|(_, &n)| n > 0)
        .map(|(k, n)| format!("{k}: {n}"))
        .collect();
    shown.join(", ")
}

fn names(cell: &Cell, in_f: &[bool]) -> String {
    let fixed: Vec<String> = (0..4 * cell.sites).filter(|&l| in_f[l]).map(|l| cell.name(l)).collect();
    format!("{} fixed link classes (x; direction): {}", fixed.len(), fixed.join(" "))
}

/// The addendum of the registration: sections D and E.
fn run_addendum(checks: &mut Checks) {
    let two = Cell::new(2);
    let all_markings: Vec<usize> = (0..16).collect();
    println!("YM-W4 addendum: exhaustive search with propagation at period two; the conditioned count");
    println!();

    println!("## D. Period two: the least K, exhaustive with propagation");
    let mut symmetric = true;
    for nu in 0..4 {
        let mut images: Vec<usize> = (0..4 * two.sites).map(|l| reflect(&two, l, nu)).collect();
        images.sort_unstable();
        images.dedup();
        symmetric &= images.len() == 4 * two.sites;
        for l in 0..4 * two.sites {
            let mut image: Vec<usize> = two.partners[l].iter().map(|&m| reflect(&two, m, nu)).collect();
            let mut direct: Vec<usize> = two.partners[reflect(&two, l, nu)].to_vec();
            image.sort_unstable();
            direct.sort_unstable();
            symmetric &= image == direct;
        }
        for (index, &(first, second)) in two.paths.iter().enumerate() {
            if index == nu {
                symmetric &= reflect(&two, first, nu) == second && reflect(&two, second, nu) == first;
            } else {
                symmetric &= reflect(&two, first, nu) == first && reflect(&two, second, nu) == second;
            }
        }
    }
    println!(
        "  {} the reflection of each direction is a bijection of the link classes that preserves the partner structure, exchanges the two links of its path and fixes the other paths: the sixteen markings are equivalent",
        checks.tag(symmetric)
    );
    for target in [13usize, 14, 15] {
        let limit = if target == 14 { 1800.0 } else { 600.0 };
        let (found, complete, nodes) = exhaustive_propagating(&two, target, false, false, &all_markings, limit);
        match (&found, complete) {
            (Some(_), _) => println!("  K <= {target}: a forest exists ({nodes} nodes)"),
            (None, true) => println!("  K <= {target}: no forest; the search over the sixteen markings is complete ({nodes} nodes)"),
            (None, false) => println!("  K <= {target}: stopped at the limit of {limit:.0} s after {nodes} nodes; not decided"),
        }
        if target == 13 {
            println!("  {} control: K <= 13 is excluded, as in the first run", checks.tag(found.is_none() && complete));
        }
        if let Some(f) = found {
            let (ok, largest, histogram) = verify(&two, &f, false);
            println!(
                "  {} verified on the torus of side 4: forest, one fixed link on every coarse path, at most one coarse site per tree; largest number of free partners {}; free links by number of free partners: {}",
                checks.tag(ok && largest <= target),
                largest,
                show(&histogram)
            );
            println!(
                "  {}; K' of this forest {}; spectral radius of the free-partner graph {:.4}",
                names(&two, &f),
                partner_counts(&two, &f, true).1,
                spectral_radius(&two, &f, false)
            );
            break;
        }
    }
    println!();

    println!("## E. The conditioned count K' (marked links frozen)");
    let mut bare = vec![false; 4 * two.sites];
    for &(first, _) in &two.paths {
        bare[first] = true;
    }
    println!(
        "  with no link fixed off the paths (first links fixed): K' = {}, K = {}",
        partner_counts(&two, &bare, true).1,
        partner_counts(&two, &bare, false).1
    );
    let mut period_two_best = 18usize;
    for target in 11..=18usize {
        let (found, complete, nodes) = exhaustive_propagating(&two, target, true, false, &all_markings, 900.0);
        match (&found, complete) {
            (Some(_), _) => println!("  K' <= {target}: a forest exists ({nodes} nodes)"),
            (None, true) => println!("  K' <= {target}: no forest; the search over the sixteen markings is complete ({nodes} nodes)"),
            (None, false) => println!("  K' <= {target}: stopped at the limit of 900 s after {nodes} nodes; not decided"),
        }
        if target == 11 {
            println!("  {} K' <= 11 is excluded at period two (the claim on paper says so at every period)", checks.tag(found.is_none() && complete));
        }
        let found = match (found, complete) {
            (None, false) => {
                let by_local_search = search(&two, target, 0x51A7_0200 + target as u64, 60.0, true);
                println!(
                    "  K' <= {target}: local search of 60 s {}",
                    if by_local_search.is_some() { "finds a forest" } else { "finds none" }
                );
                by_local_search
            }
            (found, _) => found,
        };
        if let Some(f) = found {
            let (ok, largest, histogram) = verify(&two, &f, true);
            println!(
                "  {} verified on the torus of side 4: forest, one fixed link on every coarse path, at most one coarse site per tree; largest K' {}; links that are neither fixed nor marked, by number of such partners: {}",
                checks.tag(ok && largest <= target),
                largest,
                show(&histogram)
            );
            println!(
                "  {}; K of this forest {}; spectral radius of the conditioned partner graph {:.4}",
                names(&two, &f),
                partner_counts(&two, &f, false).1,
                spectral_radius(&two, &f, true)
            );
            period_two_best = largest;
            break;
        }
    }
    let four = Cell::new(4);
    let mut period_four_best = period_two_best;
    for target in (12..period_two_best).rev() {
        match search(&four, target, 0x51A7_0300 + target as u64, 600.0, true) {
            None => println!("  period four, K' <= {target}: no forest found by local search in 600 s (not exhaustive)"),
            Some(f) => {
                let (ok, largest, histogram) = verify(&four, &f, true);
                println!(
                    "  period four, K' <= {target}: FOUND; {} verified on the torus of side 8: largest K' {}; by number of partners: {}; K of this forest {}; spectral radius {:.4}",
                    checks.tag(ok && largest <= target),
                    largest,
                    show(&histogram),
                    partner_counts(&four, &f, false).1,
                    spectral_radius(&four, &f, true)
                );
                println!("  {}", names(&four, &f));
                period_four_best = period_four_best.min(largest);
            }
        }
    }
    println!(
        "  least K' found: period two {period_two_best}, period four {period_four_best}; ranges beta < {:.4} and beta < {:.4}",
        4.0 / period_two_best as f64,
        4.0 / period_four_best as f64
    );
    println!();
}

/// The second addendum of the registration: section F, the wider class (C4') at period two.
fn run_wider(checks: &mut Checks) {
    let two = Cell::new(2);
    let all_markings: Vec<usize> = (0..16).collect();
    println!("YM-W4 second addendum: period two, the wider class (C4')");
    println!();
    println!("## F. Trees without a coarse site may be infinite");
    // Controls for the test of the class on the components of the cell.
    let link = |site: [usize; 4], mu: usize| 4 * (site[0] + 2 * (site[1] + 2 * (site[2] + 2 * site[3]))) + mu;
    let set = |links: &[usize]| {
        let mut in_f = vec![false; 4 * two.sites];
        for &l in links {
            in_f[l] = true;
        }
        in_f
    };
    let line_through_coarse = set(&[link([0, 0, 0, 0], 0), link([1, 0, 0, 0], 0)]);
    let line_elsewhere = set(&[link([0, 1, 0, 0], 0), link([1, 1, 0, 0], 0)]);
    let plaquette = set(&[link([0, 0, 1, 0], 0), link([1, 0, 1, 0], 1), link([0, 1, 1, 0], 0), link([0, 0, 1, 0], 1)]);
    let two_lines = set(&[link([0, 0, 1, 0], 0), link([1, 0, 1, 0], 0), link([0, 0, 1, 0], 1), link([0, 1, 1, 0], 1)]);
    let controls = !acyclic_in_z4(&two, &line_through_coarse, true)
        && acyclic_in_z4(&two, &line_through_coarse, false)
        && acyclic_in_z4(&two, &line_elsewhere, true)
        && !acyclic_in_z4(&two, &plaquette, false)
        && !acyclic_in_z4(&two, &two_lines, false);
    println!(
        "  {} test of the class: a straight line through the coarse sites is rejected, one that avoids them accepted, a plaquette rejected, two crossing lines rejected",
        checks.tag(controls)
    );
    for (label, conditioned, first) in [("K", false, 12usize), ("K'", true, 11usize)] {
        for target in first..=15usize {
            let (found, complete, nodes) = exhaustive_propagating(&two, target, conditioned, true, &all_markings, 900.0);
            match (&found, complete) {
                (Some(_), _) => println!("  {label} <= {target}: a set exists ({nodes} nodes)"),
                (None, true) => println!("  {label} <= {target}: none; the search over the sixteen markings is complete ({nodes} nodes)"),
                (None, false) => println!("  {label} <= {target}: stopped at the limit of 900 s after {nodes} nodes; not decided"),
            }
            if target == first {
                println!(
                    "  {} control: {label} <= {target} is excluded (on paper at every period)",
                    checks.tag(found.is_none() && complete)
                );
            }
            if let Some(f) = found {
                let (ok, largest, histogram) = verify_in_class(&two, &f, conditioned, true);
                let mut parent: Vec<usize> = (0..two.sites).collect();
                let mut components = two.sites;
                for l in 0..4 * two.sites {
                    if f[l] {
                        let a = find(&mut parent, l / 4);
                        let b = find(&mut parent, two.shift(l / 4, l % 4, 1));
                        if a != b {
                            parent[a] = b;
                            components -= 1;
                        }
                    }
                }
                let links = f.iter().filter(|&&b| b).count();
                println!(
                    "  {} verified: one fixed link on every coarse path; no cycle in Z^4 and at most one coarse site per tree (components of the cell); on the torus of side 4 the largest {label} is {}; links by number of partners: {}",
                    checks.tag(ok && largest <= target),
                    largest,
                    show(&histogram)
                );
                println!(
                    "  {}; {} components of the cell, {} of them with a cycle (infinite trees); the other count of this set is {}; spectral radius {:.4}",
                    names(&two, &f),
                    components,
                    links + components - two.sites,
                    partner_counts(&two, &f, !conditioned).1,
                    spectral_radius(&two, &f, conditioned)
                );
                break;
            }
        }
    }
    println!();
}

fn main() {
    let start = Instant::now();
    let mut checks = Checks { passed: 0, failed: 0 };
    let mode = std::env::args().nth(1);
    if matches!(mode.as_deref(), Some("addendum") | Some("wider") | Some("checks") | Some("calibrate")) {
        match mode.as_deref() {
            Some("addendum") => run_addendum(&mut checks),
            Some("wider") => run_wider(&mut checks),
            Some("calibrate") => run_calibration(&mut checks),
            _ => run_checks(&mut checks),
        }
        println!("Summary: {} passed, {} failed; wall time {:.0} s", checks.passed, checks.failed, start.elapsed().as_secs_f64());
        if checks.failed > 0 {
            std::process::exit(1);
        }
        return;
    }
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
    let acyclic = covers.iter().filter(|f| acyclic_in_z4(&two, f, false)).count();
    let direction_fields = covers
        .iter()
        .filter(|f| (0..two.sites).all(|s| (0..4).filter(|&mu| f[4 * s + mu]).count() == 1))
        .count();
    let acyclic_fields = covers
        .iter()
        .filter(|f| acyclic_in_z4(&two, f, false) && (0..two.sites).all(|s| (0..4).filter(|&mu| f[4 * s + mu]).count() == 1))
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

    if mode.as_deref() == Some("covers") {
        println!("Summary: {} passed, {} failed; wall time {:.0} s", checks.passed, checks.failed, start.elapsed().as_secs_f64());
        return;
    }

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
            if let Some(f) = search(&two, target, 0x51A7_0002 + target as u64, 60.0, false) {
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
        let (ok, largest, histogram) = verify(&two, in_f, false);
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
        let radius = spectral_radius(&two, in_f, false);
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
        match search(&four, target, 0x51A7_0100 + target as u64, budget, false) {
            None => println!("  K <= {target}: no forest found in {budget:.0} s"),
            Some(in_f) => {
                let (ok, largest, histogram) = verify(&four, &in_f, false);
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
                    spectral_radius(&four, &in_f, false)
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
