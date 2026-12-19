//! YM-M2S: constrained (nested, conditional) SU(2) Wilson sampler for the registered design YM-HEX7b-M2.
//!
//! Rust standard library only; it reuses `su2` (Kennedy-Pendleton heat bath, over-relaxation, Haar), `philox`
//! (counter-based streams), `torus` (index conventions), `wilson::Lattice` (storage and staple sums) and
//! `character` (Bessel functions for the exact checks) of this crate. One thread, CPU only.
//!
//! Subcommands (`ym_m2s_sampler <command> [--key value ...]`):
//!   run       the M2 pipeline: an outer Wilson chain on the periodic torus of fine side N (any beta >= 0) and, for
//!             each outer configuration and each cube class k, independent inner chains conditioned on
//!               F: the fine exterior of the cube V' of side n' at offset x' = (1,..,1,0,..,0) (k ones) held fixed
//!                  (the links with base point in x' + [0,n')^D are free), original gauge;
//!               G: the coarse links outside T held fixed, exactly, in the rooted factor-two chart (forest links
//!                  are the identity, the second half of each straight coarse product is the prescribed coarse
//!                  link; the second halves of the coarse links in T are free);
//!               H: the same conditioning as G realized by freezing both path links of every coarse link outside T
//!                  (original gauge); equivalent for gauge-invariant functions, kept as a cross-check.
//!             and writes the values g_P = (1/2) tr W_P of the coarse plaquettes P of R (those containing a coarse
//!             link of T) of the outer configuration and of each inner copy at the checkpoints.
//!   summary   quick-look reduction of a `run` file (text or binary). NOT the registered reducer of M2.
//!   bench     timing of one composite update for the free sets of N = 8 and N = 12 (no observable recorded).
//!   validate  the checks registered in ledger/evidence/YM-M2S/validation-design.md.
//!
//! Definitions. Fine link (x, mu) runs from x to x + e_mu. The coarse link (y, nu), y in (Z/L)^D, L = N/2, is the
//! ordered product of the fine links (2y, nu) and (2y + e_nu, nu). The coarse plaquette (y, mu < nu) has
//! W_P = W(y,mu) W(y+e_mu,nu) W(y+e_nu,mu)^dagger W(y,nu)^dagger and g_P = a0(W_P) = (1/2) tr W_P.
//! The parity mask of a fine site has bit i set when its coordinate i is odd. A link (x, mu) is a forest link when
//! the mask of x has no bit <= mu set (the parent of a nonroot site removes its lowest set bit) and a prescribed
//! link when the mask of x is exactly the bit mu (the second half of a straight coarse product).
//!
//! Update. A composite update is one heat-bath sweep followed by `--overrelax` over-relaxation sweeps, over the free
//! links in increasing link index (Gauss-Seidel); each link update draws from Stream::new(seed, sweep, link, replica)
//! so that the output is a function of the options alone. The registered design uses `--overrelax 0`.
//!
//! Output of `run` (text format, one line per record; `--format bin` writes the same records in binary):
//!   header lines starting with `# `, ending with `# BEGIN-DATA` (text) or `# BEGIN-BINARY` + newline (binary);
//!   `# CLASS k r=<|R|> t=<|T|> vprime=<number of links of V'> offset=<x'>` per class, then
//!   `# PLAQ k i y0 .. y(D-1) mu nu u` per coarse plaquette of R in the order of the value vectors
//!   (u = number of fine plaquettes of its 2x2 tiling that contain no link of V');
//!   `O cfg k g_0 .. g_{r-1}`                      the outer configuration (original gauge);
//!   `C cfg k kind copy s g_0 .. g_{r-1}`          inner copy `copy` of conditioning `kind` in {F,G,H} after
//!                                                 s composite updates.
//!   Values are the shortest round-trip decimal of the binary64 (`{:e}`). Binary record: u8 tag (0 = O, 1 = C),
//!   u8 kind (0,1,2 = F,G,H; 255 for O), u8 class k, u8 copy, u32 cfg, u32 s (little endian), then r binary64
//!   little endian. The registered estimator is V(P) = (1/2) mean of (g_P(O) - g_P(copy))^2, see design-M2.
use lattice_gauge::character::{bessel_i, torus_plaquette_2d};
use lattice_gauge::philox::Stream;
use lattice_gauge::su2::{self, Quaternion};
use lattice_gauge::torus::Torus;
use lattice_gauge::wilson::Lattice;
use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use std::time::Instant;

type Q = Quaternion;
const ID: Q = Quaternion::IDENTITY;

// ---------------------------------------------------------------------------------------------------------------
// small helpers

fn splitmix(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

fn mix(a: u64, b: u64) -> u64 {
    splitmix(a ^ splitmix(b.wrapping_add(0xD1B5_4A32_D192_ED03)))
}

struct Args {
    map: HashMap<String, String>,
    rest: Vec<String>,
}

impl Args {
    fn parse(v: &[String]) -> Args {
        let mut map = HashMap::new();
        let mut rest = Vec::new();
        let mut i = 0;
        while i < v.len() {
            if let Some(k) = v[i].strip_prefix("--") {
                map.insert(k.to_string(), v.get(i + 1).cloned().unwrap_or_default());
                i += 2;
            } else {
                rest.push(v[i].clone());
                i += 1;
            }
        }
        Args { map, rest }
    }
    fn get<T: std::str::FromStr>(&self, key: &str, default: T) -> T {
        match self.map.get(key) {
            Some(s) => s.parse().unwrap_or_else(|_| panic!("bad value for --{key}: {s}")),
            None => default,
        }
    }
    fn list<T: std::str::FromStr>(&self, key: &str, default: &[T]) -> Vec<T>
    where
        T: Clone,
    {
        match self.map.get(key) {
            Some(s) => s.split(',').map(|x| x.trim().parse().unwrap_or_else(|_| panic!("bad list value for --{key}: {x}"))).collect(),
            None => default.to_vec(),
        }
    }
}

fn near(a: Q, b: Q) -> f64 {
    (0..4).map(|i| (a.a[i] - b.a[i]).abs()).fold(0.0, f64::max)
}

fn same_bits(a: Q, b: Q) -> bool {
    (0..4).all(|i| a.a[i].to_bits() == b.a[i].to_bits())
}

fn haar_links(links: &mut [Q], seed: u64) {
    for (i, u) in links.iter_mut().enumerate() {
        *u = su2::haar(&mut Stream::new(seed, u32::MAX, i as u32, 0));
    }
}

fn all_plaquettes(t: &Torus, links: &[Q]) -> Vec<f64> {
    let d = t.dimension();
    let mut out = vec![0.0; t.plaquette_count()];
    for site in 0..t.site_count() {
        for mu in 0..d {
            let x_mu = t.neighbor(site, mu, true);
            for nu in mu + 1..d {
                let x_nu = t.neighbor(site, nu, true);
                let p = links[t.link_index(site, mu)]
                    .mul(links[t.link_index(x_mu, nu)])
                    .mul(links[t.link_index(x_nu, mu)].conj())
                    .mul(links[t.link_index(site, nu)].conj());
                out[t.plaquette_index(site, mu, nu)] = p.half_trace();
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------------------------------------------
// geometry of the factor-two chart

struct Geom {
    d: usize,
    n: usize,
    l: usize,
    torus: Torus,
    ctorus: Torus,
    parity: Vec<u32>,
    parent: Vec<Option<(usize, usize)>>,
    order: Vec<usize>,
    paths: Vec<[usize; 2]>,
    presc_cid: Vec<usize>,
    path_cid: Vec<usize>,
    cplaq: Vec<[usize; 4]>,
}

const NONE: usize = usize::MAX;

impl Geom {
    fn new(d: usize, n: usize) -> Result<Geom, String> {
        if n % 2 != 0 || n < 4 {
            return Err("the chart needs an even fine side of at least 4".into());
        }
        let l = n / 2;
        let torus = Torus::new(&vec![n; d]).ok_or("bad torus")?;
        let ctorus = Torus::new(&vec![l; d]).ok_or("bad coarse torus")?;
        let sites = torus.site_count();
        let mut parity = vec![0u32; sites];
        let mut parent = vec![None; sites];
        for s in 0..sites {
            let c = torus.site_coordinates(s);
            parity[s] = (0..d).map(|i| ((c[i] & 1) as u32) << i).sum();
        }
        for s in 0..sites {
            if parity[s] != 0 {
                let axis = parity[s].trailing_zeros() as usize;
                parent[s] = Some((torus.neighbor(s, axis, false), axis));
            }
        }
        let mut order: Vec<usize> = (0..sites).collect();
        order.sort_by_key(|&s| (parity[s].count_ones(), s));
        let mut paths = vec![[0usize; 2]; ctorus.link_count()];
        let mut presc_cid = vec![NONE; torus.link_count()];
        let mut path_cid = vec![NONE; torus.link_count()];
        for cs in 0..ctorus.site_count() {
            let y = ctorus.site_coordinates(cs);
            let fine: Vec<usize> = y.iter().map(|v| 2 * v).collect();
            let s = torus.site_index(&fine);
            for nu in 0..d {
                let first = torus.link_index(s, nu);
                let second = torus.link_index(torus.neighbor(s, nu, true), nu);
                let cid = ctorus.link_index(cs, nu);
                paths[cid] = [first, second];
                presc_cid[second] = cid;
                if path_cid[first] != NONE || path_cid[second] != NONE {
                    return Err("a fine link lies on two straight paths".into());
                }
                path_cid[first] = cid;
                path_cid[second] = cid;
            }
        }
        let mut cplaq = vec![[0usize; 4]; ctorus.plaquette_count()];
        for cs in 0..ctorus.site_count() {
            for mu in 0..d {
                for nu in mu + 1..d {
                    cplaq[ctorus.plaquette_index(cs, mu, nu)] = ctorus.plaquette_links(cs, mu, nu);
                }
            }
        }
        Ok(Geom { d, n, l, torus, ctorus, parity, parent, order, paths, presc_cid, path_cid, cplaq })
    }

    fn is_forest(&self, link: usize) -> bool {
        let (s, mu) = (link / self.d, link % self.d);
        self.parity[s] & ((2u32 << mu) - 1) == 0
    }
    fn is_prescribed(&self, link: usize) -> bool {
        let (s, mu) = (link / self.d, link % self.d);
        self.parity[s] == 1u32 << mu
    }

    fn coarse_value(&self, links: &[Q], cid: usize) -> Q {
        let p = self.paths[cid];
        links[p[0]].mul(links[p[1]])
    }
    fn coarse_trace(&self, links: &[Q], pid: usize) -> f64 {
        let c = self.cplaq[pid];
        self.coarse_value(links, c[0])
            .mul(self.coarse_value(links, c[1]))
            .mul(self.coarse_value(links, c[2]).conj())
            .mul(self.coarse_value(links, c[3]).conj())
            .half_trace()
    }

    /// Rooted chart of an outer configuration: gauge transformation by the transport along the forest.
    fn to_rooted(&self, links: &[Q]) -> Result<Vec<Q>, String> {
        let mut frame = vec![ID; self.torus.site_count()];
        for &s in &self.order {
            if let Some((p, axis)) = self.parent[s] {
                frame[s] = frame[p].mul(links[self.torus.link_index(p, axis)]);
            }
        }
        let mut out = vec![ID; links.len()];
        for s in 0..self.torus.site_count() {
            for mu in 0..self.d {
                let li = self.torus.link_index(s, mu);
                let end = self.torus.neighbor(s, mu, true);
                let t = frame[s].mul(links[li]).mul(frame[end].conj());
                if self.is_forest(li) {
                    if near(t, ID) > 1e-11 {
                        return Err("forest link is not the identity after the transformation".into());
                    }
                    out[li] = ID;
                } else if self.is_prescribed(li) {
                    let direct = self.coarse_value(links, self.presc_cid[li]);
                    if near(t, direct) > 1e-11 {
                        return Err("prescribed half differs from the direct straight product".into());
                    }
                    out[li] = direct;
                } else {
                    out[li] = t;
                }
            }
        }
        Ok(out)
    }

    fn all_free(&self) -> Constraint {
        Constraint::new(vec![true; self.torus.link_count()], "all links free, original gauge")
    }
    /// Chart conditioning: free = non-forest, minus the second halves of the fixed coarse links, minus `extra_fixed`.
    fn chart_constraint(&self, fixed_coarse: &[bool], extra_fixed: &[usize]) -> Constraint {
        let mut free = vec![true; self.torus.link_count()];
        for li in 0..free.len() {
            if self.is_forest(li) || (self.is_prescribed(li) && fixed_coarse[self.presc_cid[li]]) {
                free[li] = false;
            }
        }
        for &e in extra_fixed {
            free[e] = false;
        }
        Constraint::new(free, "rooted chart, coarse links fixed")
    }
    fn cube_mask(&self, vprime: &[bool]) -> Constraint {
        Constraint::new(vprime.to_vec(), "fine exterior of V' fixed")
    }
    fn path_frozen(&self, fixed_coarse: &[bool]) -> Constraint {
        let free = (0..self.torus.link_count()).map(|li| self.path_cid[li] == NONE || !fixed_coarse[self.path_cid[li]]).collect();
        Constraint::new(free, "path links of fixed coarse links frozen")
    }
}

struct Constraint {
    is_free: Vec<bool>,
    free: Vec<usize>,
    #[allow(dead_code)]
    label: String,
}

impl Constraint {
    fn new(is_free: Vec<bool>, label: &str) -> Constraint {
        let free = (0..is_free.len()).filter(|&i| is_free[i]).collect();
        Constraint { is_free, free, label: label.to_string() }
    }
}

/// One cube class: V', T, R and the untouched counts.
struct ClassData {
    k: usize,
    offset: Vec<usize>,
    vprime: Vec<bool>,
    vprime_links: usize,
    t_mask: Vec<bool>,
    t_list: Vec<usize>,
    r: Vec<usize>,
    untouched: Vec<u8>,
    cons_f: Constraint,
    cons_g: Constraint,
    cons_h: Constraint,
}

impl ClassData {
    fn new(g: &Geom, nprime: usize, k: usize) -> Result<ClassData, String> {
        if nprime >= g.n || k > g.d {
            return Err("cube too large or class out of range".into());
        }
        let mut offset = vec![0usize; g.d];
        for o in offset.iter_mut().take(k) {
            *o = 1;
        }
        let mut vprime = vec![false; g.torus.link_count()];
        for s in 0..g.torus.site_count() {
            let c = g.torus.site_coordinates(s);
            if (0..g.d).all(|i| (c[i] + g.n - offset[i]) % g.n < nprime) {
                for mu in 0..g.d {
                    vprime[g.torus.link_index(s, mu)] = true;
                }
            }
        }
        let vprime_links = vprime.iter().filter(|&&b| b).count();
        let mut t_mask = vec![false; g.ctorus.link_count()];
        for cid in 0..t_mask.len() {
            t_mask[cid] = g.paths[cid].iter().any(|&li| vprime[li]);
        }
        let t_list: Vec<usize> = (0..t_mask.len()).filter(|&c| t_mask[c]).collect();
        let r: Vec<usize> = (0..g.cplaq.len()).filter(|&pid| g.cplaq[pid].iter().any(|&c| t_mask[c])).collect();
        let planes = g.ctorus.plane_count();
        let mut untouched = Vec::with_capacity(r.len());
        for &pid in &r {
            let (cs, plane) = (pid / planes, pid % planes);
            let (mu, nu) = g.ctorus.plane_directions(plane);
            let y = g.ctorus.site_coordinates(cs);
            let mut u = 0u8;
            for a in 0..2 {
                for b in 0..2 {
                    let mut c: Vec<usize> = y.iter().map(|v| 2 * v).collect();
                    c[mu] += a;
                    c[nu] += b;
                    let site = g.torus.site_index(&c);
                    if g.torus.plaquette_links(site, mu, nu).iter().all(|&li| !vprime[li]) {
                        u += 1;
                    }
                }
            }
            untouched.push(u);
        }
        let fixed_coarse: Vec<bool> = t_mask.iter().map(|&t| !t).collect();
        let cons_f = g.cube_mask(&vprime);
        let cons_g = g.chart_constraint(&fixed_coarse, &[]);
        let cons_h = g.path_frozen(&fixed_coarse);
        Ok(ClassData { k, offset, vprime, vprime_links, t_mask, t_list, r, untouched, cons_f, cons_g, cons_h })
    }

    fn traces(&self, g: &Geom, links: &[Q]) -> Vec<f64> {
        self.r.iter().map(|&pid| g.coarse_trace(links, pid)).collect()
    }
}

// ---------------------------------------------------------------------------------------------------------------
// the conditional update

#[derive(Clone, Copy, PartialEq, Eq)]
enum Move {
    HeatBath,
    HeatBathBroken,
    OverRelax,
}

fn sweep(lat: &mut Lattice, free: &[usize], mv: Move, seed: u64, sweep_index: u32, replica: u32) {
    let d = lat.torus.dimension();
    for &link in free {
        let (site, mu) = (link / d, link % d);
        let w = lat.staple(site, mu);
        let u = match mv {
            Move::HeatBath => su2::heat_bath(w, lat.beta, &mut Stream::new(seed, sweep_index, link as u32, replica)),
            Move::HeatBathBroken => su2::heat_bath_broken(w, lat.beta, &mut Stream::new(seed, sweep_index, link as u32, replica)),
            Move::OverRelax => su2::overrelax(lat.links[link], w),
        };
        lat.links[link] = u.normalized();
    }
}

fn composite(lat: &mut Lattice, free: &[usize], or_count: usize, seed: u64, sw: &mut u32, replica: u32, broken: bool) {
    sweep(lat, free, if broken { Move::HeatBathBroken } else { Move::HeatBath }, seed, *sw, replica);
    *sw += 1;
    for _ in 0..or_count {
        sweep(lat, free, Move::OverRelax, seed, *sw, replica);
        *sw += 1;
    }
}

fn check_fixed(start: &[Q], cur: &[Q], cons: &Constraint) -> Result<(), String> {
    for li in 0..start.len() {
        if !cons.is_free[li] && !same_bits(start[li], cur[li]) {
            return Err(format!("fixed link {li} changed"));
        }
    }
    Ok(())
}

// ---------------------------------------------------------------------------------------------------------------
// records, sinks, reading

#[derive(Clone, Copy, PartialEq, Eq, Debug, PartialOrd, Ord)]
enum Kind {
    F,
    G,
    H,
}

impl Kind {
    fn code(self) -> u8 {
        self as u8
    }
    fn letter(self) -> char {
        ['F', 'G', 'H'][self as usize]
    }
    fn from_code(c: u8) -> Kind {
        [Kind::F, Kind::G, Kind::H][c as usize]
    }
    fn from_letter(c: &str) -> Kind {
        match c {
            "F" => Kind::F,
            "G" => Kind::G,
            "H" => Kind::H,
            _ => panic!("bad kind {c}"),
        }
    }
}

struct Record<'a> {
    tag: u8, // 0 = outer, 1 = copy
    cfg: u32,
    class: u8,
    kind: u8,
    copy: u8,
    s: u32,
    g: &'a [f64],
}

trait Sink {
    fn begin(&mut self, header: &str);
    fn put(&mut self, r: &Record);
    fn end(&mut self) {}
}

struct TextSink<W: Write> {
    w: W,
}

impl<W: Write> Sink for TextSink<W> {
    fn begin(&mut self, header: &str) {
        self.w.write_all(header.as_bytes()).unwrap();
        self.w.write_all(b"# BEGIN-DATA\n").unwrap();
    }
    fn put(&mut self, r: &Record) {
        let mut line = String::new();
        if r.tag == 0 {
            line.push_str(&format!("O {} {}", r.cfg, r.class));
        } else {
            line.push_str(&format!("C {} {} {} {} {}", r.cfg, r.class, Kind::from_code(r.kind).letter(), r.copy, r.s));
        }
        for v in r.g {
            line.push_str(&format!(" {v:e}"));
        }
        line.push('\n');
        self.w.write_all(line.as_bytes()).unwrap();
    }
    fn end(&mut self) {
        self.w.flush().unwrap();
    }
}

struct BinSink<W: Write> {
    w: W,
}

impl<W: Write> Sink for BinSink<W> {
    fn begin(&mut self, header: &str) {
        self.w.write_all(header.as_bytes()).unwrap();
        self.w.write_all(b"# BEGIN-BINARY\n").unwrap();
    }
    fn put(&mut self, r: &Record) {
        let mut buf = Vec::with_capacity(12 + 8 * r.g.len());
        buf.extend_from_slice(&[r.tag, r.kind, r.class, r.copy]);
        buf.extend_from_slice(&r.cfg.to_le_bytes());
        buf.extend_from_slice(&r.s.to_le_bytes());
        for v in r.g {
            buf.extend_from_slice(&v.to_le_bytes());
        }
        self.w.write_all(&buf).unwrap();
    }
    fn end(&mut self) {
        self.w.flush().unwrap();
    }
}

#[derive(Clone, Debug, PartialEq)]
struct MemRec {
    tag: u8,
    cfg: u32,
    class: u8,
    kind: u8,
    copy: u8,
    s: u32,
    g: Vec<f64>,
}

struct MemSink {
    recs: Vec<MemRec>,
}

impl Sink for MemSink {
    fn begin(&mut self, _header: &str) {}
    fn put(&mut self, r: &Record) {
        self.recs.push(MemRec { tag: r.tag, cfg: r.cfg, class: r.class, kind: r.kind, copy: r.copy, s: r.s, g: r.g.to_vec() });
    }
}

/// Parse a `run` file (text or binary): the number r of values per class and the records.
fn parse_stream(bytes: &[u8]) -> Result<(BTreeMap<u8, usize>, Vec<MemRec>), String> {
    let mut pos = 0usize;
    let mut r_of: BTreeMap<u8, usize> = BTreeMap::new();
    let mut binary = None;
    while pos < bytes.len() {
        let end = bytes[pos..].iter().position(|&b| b == b'\n').ok_or("truncated header")? + pos;
        let line = std::str::from_utf8(&bytes[pos..end]).map_err(|_| "header is not utf-8")?;
        pos = end + 1;
        if let Some(rest) = line.strip_prefix("# CLASS ") {
            let mut it = rest.split_whitespace();
            let k: u8 = it.next().ok_or("bad CLASS line")?.parse().map_err(|_| "bad class")?;
            for tok in it {
                if let Some(v) = tok.strip_prefix("r=") {
                    r_of.insert(k, v.parse().map_err(|_| "bad r")?);
                }
            }
        }
        if line == "# BEGIN-DATA" {
            binary = Some(false);
            break;
        }
        if line == "# BEGIN-BINARY" {
            binary = Some(true);
            break;
        }
    }
    let binary = binary.ok_or("no BEGIN marker")?;
    let mut recs = Vec::new();
    if !binary {
        let text = std::str::from_utf8(&bytes[pos..]).map_err(|_| "data is not utf-8")?;
        for line in text.lines() {
            let mut it = line.split_whitespace();
            let tag = it.next().ok_or("empty line")?;
            let cfg: u32 = it.next().ok_or("cfg")?.parse().map_err(|_| "cfg")?;
            let class: u8 = it.next().ok_or("class")?.parse().map_err(|_| "class")?;
            let (t, kind, copy, s) = if tag == "O" {
                (0u8, 255u8, 0u8, 0u32)
            } else {
                let kind = Kind::from_letter(it.next().ok_or("kind")?).code();
                let copy: u8 = it.next().ok_or("copy")?.parse().map_err(|_| "copy")?;
                let s: u32 = it.next().ok_or("s")?.parse().map_err(|_| "s")?;
                (1u8, kind, copy, s)
            };
            let g: Vec<f64> = it.map(|x| x.parse::<f64>().map_err(|_| "value".to_string())).collect::<Result<_, _>>()?;
            if g.len() != *r_of.get(&class).ok_or("class without CLASS line")? {
                return Err("record length differs from the header".into());
            }
            recs.push(MemRec { tag: t, cfg, class, kind, copy, s, g });
        }
    } else {
        while pos < bytes.len() {
            if pos + 12 > bytes.len() {
                return Err("truncated binary record".into());
            }
            let (tag, kind, class, copy) = (bytes[pos], bytes[pos + 1], bytes[pos + 2], bytes[pos + 3]);
            let cfg = u32::from_le_bytes(bytes[pos + 4..pos + 8].try_into().unwrap());
            let s = u32::from_le_bytes(bytes[pos + 8..pos + 12].try_into().unwrap());
            pos += 12;
            let r = *r_of.get(&class).ok_or("class without CLASS line")?;
            if pos + 8 * r > bytes.len() {
                return Err("truncated binary payload".into());
            }
            let g = (0..r).map(|i| f64::from_le_bytes(bytes[pos + 8 * i..pos + 8 * i + 8].try_into().unwrap())).collect();
            pos += 8 * r;
            recs.push(MemRec { tag, cfg, class, kind, copy, s, g });
        }
    }
    Ok((r_of, recs))
}

fn mean_se(x: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let m = x.iter().sum::<f64>() / n;
    if x.len() < 2 {
        return (m, f64::NAN);
    }
    let v = x.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (n - 1.0);
    (m, (v / n).sqrt())
}

/// Per (class, kind, s): per-configuration scalars of the quick-look estimators.
struct SummaryRow {
    class: u8,
    kind: u8,
    s: u32,
    v_o: Vec<f64>,  // (1/2) mean over copies and P of (g_O - g_copy)^2, one value per configuration
    v_cc: Vec<f64>, // (1/2) mean over pairs of copies and P of (g_c - g_c')^2
    gm: Vec<f64>,   // mean over copies and P of g_copy
}

fn summarize(recs: &[MemRec]) -> Vec<SummaryRow> {
    let mut outer: BTreeMap<(u32, u8), &MemRec> = BTreeMap::new();
    let mut copies: BTreeMap<(u8, u8, u32, u32), Vec<&MemRec>> = BTreeMap::new();
    for r in recs {
        if r.tag == 0 {
            outer.insert((r.cfg, r.class), r);
        } else {
            copies.entry((r.class, r.kind, r.s, r.cfg)).or_default().push(r);
        }
    }
    let mut rows: BTreeMap<(u8, u8, u32), SummaryRow> = BTreeMap::new();
    for ((class, kind, s, cfg), cs) in &copies {
        let o = outer[&(*cfg, *class)];
        let row = rows.entry((*class, *kind, *s)).or_insert_with(|| SummaryRow { class: *class, kind: *kind, s: *s, v_o: vec![], v_cc: vec![], gm: vec![] });
        let r = o.g.len() as f64;
        let mut vo = 0.0;
        let mut gm = 0.0;
        for c in cs {
            vo += o.g.iter().zip(&c.g).map(|(a, b)| 0.5 * (a - b) * (a - b)).sum::<f64>() / r;
            gm += c.g.iter().sum::<f64>() / r;
        }
        row.v_o.push(vo / cs.len() as f64);
        row.gm.push(gm / cs.len() as f64);
        if cs.len() >= 2 {
            let (mut vcc, mut np) = (0.0, 0.0);
            for i in 0..cs.len() {
                for j in i + 1..cs.len() {
                    vcc += cs[i].g.iter().zip(&cs[j].g).map(|(a, b)| 0.5 * (a - b) * (a - b)).sum::<f64>() / r;
                    np += 1.0;
                }
            }
            row.v_cc.push(vcc / np);
        }
    }
    rows.into_values().collect()
}

fn print_summary(rows: &[SummaryRow]) {
    println!("# quick-look, not the registered reducer: pooled over P and configurations; V_O = (1/2) mean (g_O - g_copy)^2, V_CC = (1/2) mean (g_c - g_c')^2");
    println!("# class kind s  configs  V_O (se)  V_CC (se)  mean g (se)");
    for r in rows {
        let (a, sa) = mean_se(&r.v_o);
        let (b, sb) = if r.v_cc.len() > 1 { mean_se(&r.v_cc) } else { (f64::NAN, f64::NAN) };
        let (c, sc) = mean_se(&r.gm);
        println!("{} {} {} {}  {:.6} ({:.6})  {:.6} ({:.6})  {:.6} ({:.6})", r.class, Kind::from_code(r.kind).letter(), r.s, r.v_o.len(), a, sa, b, sb, c, sc);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// the M2 pipeline

#[derive(Clone)]
struct Params {
    d: usize,
    n: usize,
    beta: f64,
    nprime: usize,
    classes: Vec<usize>,
    copies: usize,
    checkpoints: Vec<u32>,
    or_count: usize,
    outer_or: usize,
    seed: u64,
    burn: usize,
    separation: usize,
    configs: usize,
    kinds: Vec<Kind>,
}

impl Params {
    fn from_args(a: &Args) -> Params {
        let kinds: Vec<String> = a.list("kinds", &["F".to_string(), "G".to_string()]);
        Params {
            d: a.get("dim", 4usize),
            n: a.get("side", 8usize),
            beta: a.get("beta", 2.4f64),
            nprime: a.get("cube", 2usize),
            classes: a.list("classes", &[0usize, 1, 2, 3, 4]),
            copies: a.get("copies", 2usize),
            checkpoints: a.list("checkpoints", &[20u32, 40, 80]),
            or_count: a.get("overrelax", 0usize),
            outer_or: a.get("outer-overrelax", 2usize),
            seed: a.get("seed", 1u64),
            burn: a.get("burn", 1000usize),
            separation: a.get("separation", 10usize),
            configs: a.get("configs", 10usize),
            kinds: kinds.iter().map(|s| Kind::from_letter(s)).collect(),
        }
    }
}

fn header_text(p: &Params, geom: &Geom, classes: &[ClassData]) -> String {
    let mut h = String::new();
    h.push_str("# M2S-SAMPLER v1 (YM-M2S)\n");
    h.push_str(&format!(
        "# params dim={} side={} beta={:e} cube={} classes={:?} copies={} checkpoints={:?} overrelax={} outer_overrelax={} seed={} burn={} separation={} configs={} kinds={:?}\n",
        p.d, p.n, p.beta, p.nprime, p.classes, p.copies, p.checkpoints, p.or_count, p.outer_or, p.seed, p.burn, p.separation, p.configs, p.kinds
    ));
    h.push_str("# g_P = (1/2) tr W_P, W_P = W(y,mu) W(y+mu,nu) W(y+nu,mu)^-1 W(y,nu)^-1, coarse link W(y,nu) = U(2y,nu) U(2y+e_nu,nu); plaquettes of R in increasing index (y site index major, plane lexicographic)\n");
    h.push_str("# kinds: F = fine exterior of V' fixed; G = coarse links outside T fixed in the rooted chart; H = path links of coarse links outside T frozen\n");
    for c in classes {
        h.push_str(&format!("# CLASS {} r={} t={} vprime={} offset={:?}\n", c.k, c.r.len(), c.t_list.len(), c.vprime_links, c.offset));
        let planes = geom.ctorus.plane_count();
        for (i, &pid) in c.r.iter().enumerate() {
            let (cs, plane) = (pid / planes, pid % planes);
            let (mu, nu) = geom.ctorus.plane_directions(plane);
            let y = geom.ctorus.site_coordinates(cs);
            let ys: Vec<String> = y.iter().map(|v| v.to_string()).collect();
            h.push_str(&format!("# PLAQ {} {} {} {} {} {}\n", c.k, i, ys.join(" "), mu, nu, c.untouched[i]));
        }
    }
    h
}

fn run_pipeline(p: &Params, sink: &mut dyn Sink) -> Result<(), String> {
    let geom = Geom::new(p.d, p.n)?;
    let classes: Vec<ClassData> = p.classes.iter().map(|&k| ClassData::new(&geom, p.nprime, k)).collect::<Result<_, _>>()?;
    sink.begin(&header_text(p, &geom, &classes));
    let dims = vec![p.n; p.d];
    let mut outer = Lattice::hot(&dims, p.beta, mix(p.seed, 0x70E), 0)?;
    outer.threads = 1;
    let mut work = Lattice::cold(&dims, p.beta, 0, 0)?;
    work.threads = 1;
    for i in 0..p.burn {
        outer.update(p.outer_or);
        if i % 100 == 99 {
            outer.reunitarize();
        }
    }
    let need_chart = p.kinds.contains(&Kind::G);
    for cfg in 0..p.configs {
        for _ in 0..p.separation {
            outer.update(p.outer_or);
        }
        outer.reunitarize();
        let u = outer.links.clone();
        let chart = if need_chart { Some(geom.to_rooted(&u)?) } else { None };
        for cd in &classes {
            let g0 = cd.traces(&geom, &u);
            sink.put(&Record { tag: 0, cfg: cfg as u32, class: cd.k as u8, kind: 255, copy: 0, s: 0, g: &g0 });
            for &kind in &p.kinds {
                let (start, cons): (&[Q], &Constraint) = match kind {
                    Kind::F => (&u, &cd.cons_f),
                    Kind::G => (chart.as_ref().unwrap(), &cd.cons_g),
                    Kind::H => (&u, &cd.cons_h),
                };
                for c in 0..p.copies {
                    work.links.copy_from_slice(start);
                    let seed = mix(mix(mix(mix(p.seed ^ 0x5EED, cfg as u64), cd.k as u64), kind.code() as u64), c as u64);
                    let (mut sw, mut done) = (0u32, 0u32);
                    for &cp in &p.checkpoints {
                        while done < cp {
                            composite(&mut work, &cons.free, p.or_count, seed, &mut sw, kind.code() as u32, false);
                            done += 1;
                        }
                        let g = cd.traces(&geom, &work.links);
                        sink.put(&Record { tag: 1, cfg: cfg as u32, class: cd.k as u8, kind: kind.code(), copy: c as u8, s: cp, g: &g });
                    }
                    check_fixed(start, &work.links, cons)?;
                }
            }
        }
    }
    sink.end();
    Ok(())
}

fn cmd_run(a: &Args) -> Result<(), String> {
    let p = Params::from_args(a);
    let format: String = a.get("format", "text".to_string());
    let out: String = a.get("out", "-".to_string());
    let writer: Box<dyn Write> = if out == "-" { Box::new(std::io::stdout()) } else { Box::new(std::fs::File::create(&out).map_err(|e| e.to_string())?) };
    let writer = std::io::BufWriter::new(writer);
    if format == "bin" {
        run_pipeline(&p, &mut BinSink { w: writer })
    } else {
        run_pipeline(&p, &mut TextSink { w: writer })
    }
}

fn cmd_summary(a: &Args) -> Result<(), String> {
    let path = a.rest.first().ok_or("usage: summary FILE")?;
    let bytes = std::fs::read(path).map_err(|e| e.to_string())?;
    let (_, recs) = parse_stream(&bytes)?;
    print_summary(&summarize(&recs));
    Ok(())
}

// ---------------------------------------------------------------------------------------------------------------
// statistics and reporting

struct Batches {
    nb: usize,
    len: usize,
    n_obs: usize,
    count: usize,
    sums: Vec<f64>,
}

impl Batches {
    fn new(n_obs: usize, total: usize, nb: usize) -> Batches {
        Batches { nb, len: total / nb, n_obs, count: 0, sums: vec![0.0; n_obs * nb] }
    }
    fn add(&mut self, x: &[f64]) {
        let b = (self.count / self.len).min(self.nb - 1);
        for (i, v) in x.iter().enumerate() {
            self.sums[i * self.nb + b] += v;
        }
        self.count += 1;
    }
    /// Mean and standard error of observable i from the batch means (the last batch absorbs the remainder).
    fn mean_se(&self, i: usize) -> (f64, f64) {
        let mut means = Vec::with_capacity(self.nb);
        for b in 0..self.nb {
            let n = if b + 1 == self.nb { self.count - self.len * (self.nb - 1) } else { self.len };
            means.push(self.sums[i * self.nb + b] / n as f64);
        }
        mean_se(&means)
    }
}

struct Report {
    pass: usize,
    fail: usize,
}

impl Report {
    fn check(&mut self, name: &str, ok: bool, detail: &str) {
        println!("[{}] {}: {}", if ok { "PASS" } else { "FAIL" }, name, detail);
        if ok {
            self.pass += 1;
        } else {
            self.fail += 1;
        }
    }
    fn compare(&mut self, name: &str, x: f64, r: f64, s: f64, zlim: f64) {
        let z = (x - r) / s;
        self.check(name, z.abs() <= zlim, &format!("estimate {x:.6} reference {r:.6} se {s:.6} z {z:+.2} (limit {zlim})"));
    }
    fn family(&mut self, name: &str, zs: &[f64], zlim: f64) {
        let mut worst = (0.0f64, 0usize);
        for (i, z) in zs.iter().enumerate() {
            if z.abs() > worst.0 || z.is_nan() {
                worst = (z.abs(), i);
            }
        }
        let over = zs.iter().filter(|z| z.abs() > zlim || z.is_nan()).count();
        self.check(name, over == 0, &format!("{} comparisons, max |z| {:.2} at index {}, {} above {zlim}", zs.len(), worst.0, worst.1, over));
    }
    /// A negative control: must fail, i.e. some |z| >= 10.
    fn control(&mut self, name: &str, zs: &[f64]) {
        let m = zs.iter().fold(0.0f64, |a, z| a.max(z.abs()));
        self.check(name, m >= 10.0, &format!("negative control, max |z| {m:.1} (the control must reach 10)"));
    }
}

// ---------------------------------------------------------------------------------------------------------------
// exact two-dimensional formulas

mod exact {
    use super::*;

    pub fn b(n: u32, beta: f64) -> f64 {
        2.0 * bessel_i(n, beta) / beta
    }
    fn rho(n: u32, beta: f64) -> f64 {
        bessel_i(n + 1, beta) / bessel_i(n, beta)
    }
    pub fn b1(n: u32, beta: f64) -> f64 {
        b(n, beta) * (rho(n, beta) + (n as f64 - 1.0) / beta)
    }
    pub fn b2(n: u32, beta: f64) -> f64 {
        let nf = n as f64;
        let r = rho(n, beta) + (nf - 1.0) / beta;
        let rp = 1.0 - rho(n, beta).powi(2) - (2.0 * nf + 1.0) / beta * rho(n, beta) - (nf - 1.0) / (beta * beta);
        b(n, beta) * (r * r + rp)
    }
    /// Moments of a plaquette on the 2D torus with v plaquettes: <a0>, <a0 a0'>, <a0^2>.
    pub fn torus_moments(beta: f64, v: i32) -> (f64, f64, f64) {
        let (mut z, mut m1, mut mp, mut ms) = (0.0, 0.0, 0.0, 0.0);
        for n in 1..=80u32 {
            let bn = b(n, beta);
            if !(bn > 0.0) {
                break;
            }
            z += bn.powi(v);
            m1 += bn.powi(v - 1) * b1(n, beta);
            mp += bn.powi(v - 2) * b1(n, beta).powi(2);
            ms += bn.powi(v - 1) * b2(n, beta);
        }
        (m1 / z, mp / z, ms / z)
    }
    /// Conditional moments given the boundary holonomy V (a0(V) = cos_theta) of a block of `a` plaquettes:
    /// E[a0(P)], E[a0(P) a0(P')], E[a0(P)^2].
    pub fn block_moments(beta: f64, a: i32, cos_theta: f64) -> (f64, f64, f64) {
        let theta = cos_theta.clamp(-1.0, 1.0).acos();
        let (mut z, mut m1, mut mp, mut ms) = (0.0, 0.0, 0.0, 0.0);
        for n in 1..=80u32 {
            let bn = b(n, beta);
            if !(bn > 0.0) {
                break;
            }
            let chi = if theta.sin().abs() < 1e-9 { n as f64 * cos_theta.signum().powi(n as i32 - 1) } else { (n as f64 * theta).sin() / theta.sin() };
            let w = n as f64 * chi;
            z += w * bn.powi(a);
            m1 += w * bn.powi(a - 1) * b1(n, beta);
            mp += w * bn.powi(a - 2) * b1(n, beta).powi(2);
            ms += w * bn.powi(a - 1) * b2(n, beta);
        }
        (m1 / z, mp / z, ms / z)
    }
}

// ---------------------------------------------------------------------------------------------------------------
// validation

fn zval(x: f64, r: f64, s: f64) -> f64 {
    if s > 0.0 {
        (x - r) / s
    } else if (x - r).abs() < 1e-15 {
        0.0
    } else {
        f64::INFINITY
    }
}

fn v_geometry(rep: &mut Report, _a: &Args) {
    println!("== G. geometry");
    // G1
    let rows: [(usize, usize, usize, usize, usize); 5] =
        [(4, 4, 240, 64, 720), (4, 8, 3840, 1024, 11520), (4, 12, 19440, 5184, 58320), (2, 4, 12, 8, 12), (2, 6, 27, 18, 27)];
    for (d, n, ef, ep, efree) in rows {
        let g = Geom::new(d, n).unwrap();
        let (mut f, mut p, mut fr) = (0, 0, 0);
        let mut overlap = 0;
        for li in 0..g.torus.link_count() {
            let (a, b) = (g.is_forest(li), g.is_prescribed(li));
            f += a as usize;
            p += b as usize;
            fr += (!a && !b) as usize;
            overlap += (a && b) as usize;
        }
        let l = n / 2;
        let formula = (n.pow(d as u32) - l.pow(d as u32), d * l.pow(d as u32), d * n.pow(d as u32) - (n.pow(d as u32) - l.pow(d as u32)) - d * l.pow(d as u32));
        rep.check(&format!("G1 counts D={d} N={n}"), (f, p, fr) == (ef, ep, efree) && formula == (ef, ep, efree) && overlap == 0, &format!("forest {f} prescribed {p} free {fr} (expected {ef} {ep} {efree}; formula {formula:?})"));
        // paths
        let mut ok = true;
        for cid in 0..g.paths.len() {
            let [first, second] = g.paths[cid];
            ok &= g.is_forest(first) && g.is_prescribed(second) && g.path_cid[first] == cid && g.path_cid[second] == cid && g.presc_cid[second] == cid;
        }
        let on_paths = g.path_cid.iter().filter(|&&c| c != NONE).count();
        ok &= on_paths == 2 * g.paths.len();
        // the parent of a nonroot site lies in the same 2^D cell
        for s in 0..g.torus.site_count() {
            if let Some((p, _)) = g.parent[s] {
                let (cs, cp) = (g.torus.site_coordinates(s), g.torus.site_coordinates(p));
                ok &= (0..d).all(|i| cs[i] / 2 == cp[i] / 2);
            }
        }
        rep.check(&format!("G1 paths D={d} N={n}"), ok, "each fine link on at most one path; first halves forest, second halves prescribed; parent in the same cell");
    }
    // G2
    let table: [(usize, usize, usize, usize, [usize; 4]); 10] = [
        (2, 0, 4, 18, [6, 0, 12, 0]),
        (2, 1, 5, 21, [6, 0, 9, 6]),
        (2, 2, 6, 23, [5, 1, 8, 9]),
        (2, 3, 7, 24, [3, 3, 9, 9]),
        (2, 4, 8, 24, [0, 6, 12, 6]),
        (4, 0, 64, 192, [96, 0, 96, 0]),
        (4, 1, 72, 204, [96, 0, 84, 24]),
        (4, 2, 80, 212, [92, 4, 80, 36]),
        (4, 3, 88, 216, [84, 12, 84, 36]),
        (4, 4, 96, 216, [72, 24, 96, 24]),
    ];
    let g8 = Geom::new(4, 8).unwrap();
    let g12 = Geom::new(4, 12).unwrap();
    for (np, k, et, er, eu) in table {
        let g = if np == 2 { &g8 } else { &g12 };
        let c = ClassData::new(g, np, k).unwrap();
        let mut u = [0usize; 4];
        for &x in &c.untouched {
            u[x as usize] += 1;
        }
        rep.check(&format!("G2 n'={np} k={k}"), c.t_list.len() == et && c.r.len() == er && u == eu && c.vprime_links == 4 * np.pow(4), &format!("|T|={} |R|={} u={:?} |V'|={} (expected {et} {er} {eu:?} {})", c.t_list.len(), c.r.len(), u, c.vprime_links, 4 * np.pow(4)));
    }
    // registered secondary plaquettes: (class, coarse y, planes (0,1)) -> expected u
    let sec: [(usize, [usize; 4], usize); 3] = [(0, [3, 0, 0, 0], 2), (0, [0, 0, 0, 0], 0), (4, [1, 1, 1, 1], 3)];
    for (k, y, eu) in sec {
        let c = ClassData::new(&g8, 2, k).unwrap();
        let cs = g8.ctorus.site_index(&y);
        let pid = g8.ctorus.plaquette_index(cs, 0, 1);
        let pos = c.r.iter().position(|&x| x == pid);
        let got = pos.map(|i| c.untouched[i] as i32).unwrap_or(-1);
        rep.check(&format!("G2 registered plaquette class {k} coarse base {y:?}"), got == eu as i32, &format!("u = {got} (expected {eu})"));
    }
    // G3
    for (d, n) in [(4usize, 4usize), (4, 8), (2, 6)] {
        let g = Geom::new(d, n).unwrap();
        let mut links = vec![ID; g.torus.link_count()];
        let (mut worst_presc, mut worst_fine, mut worst_coarse, mut worst_norm) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let mut forest_ok = true;
        for cfg in 0..30u64 {
            haar_links(&mut links, mix(77, cfg));
            let ch = g.to_rooted(&links).unwrap();
            for li in 0..links.len() {
                if g.is_forest(li) {
                    forest_ok &= same_bits(ch[li], ID);
                }
                if g.is_prescribed(li) {
                    worst_presc = worst_presc.max(near(ch[li], g.coarse_value(&links, g.presc_cid[li])));
                }
                worst_norm = worst_norm.max((ch[li].norm_sq() - 1.0).abs());
            }
            let (pa, pb) = (all_plaquettes(&g.torus, &links), all_plaquettes(&g.torus, &ch));
            for i in 0..pa.len() {
                worst_fine = worst_fine.max((pa[i] - pb[i]).abs());
            }
            for pid in 0..g.cplaq.len() {
                worst_coarse = worst_coarse.max((g.coarse_trace(&links, pid) - g.coarse_trace(&ch, pid)).abs());
            }
        }
        rep.check(&format!("G3 chart identities D={d} N={n}"), forest_ok && worst_presc < 1e-12 && worst_fine < 1e-12 && worst_coarse < 1e-12 && worst_norm < 1e-12, &format!("forest bitwise identity {forest_ok}; max |prescribed - direct| {worst_presc:.2e}; fine traces {worst_fine:.2e}; coarse traces {worst_coarse:.2e}; norm {worst_norm:.2e}"));
    }
}

fn all_fixed_count_by_coordinates(g: &Geom) -> usize {
    // independent of Geom::is_forest: fixedness from the coordinates of the base site
    let fixed = |site: usize, mu: usize| {
        let c = g.torus.site_coordinates(site);
        let forest = (0..=mu).all(|i| c[i] % 2 == 0);
        let presc = c[mu] % 2 == 1 && (0..g.d).filter(|&i| i != mu).all(|i| c[i] % 2 == 0);
        forest || presc
    };
    let t = &g.torus;
    let mut count = 0;
    for site in 0..t.site_count() {
        for mu in 0..g.d {
            for nu in mu + 1..g.d {
                let links = t.plaquette_links(site, mu, nu);
                if links.iter().all(|&li| fixed(li / g.d, li % g.d)) {
                    count += 1;
                }
            }
        }
    }
    count
}

fn v_a_plaquettes(rep: &mut Report, a: &Args) {
    println!("== A1. beta = 0, plaquettes with a free link (D=4, N=4, all coarse links fixed)");
    let (d, n) = (4usize, 4usize);
    let configs: usize = a.get("configs", 4000);
    let seed: u64 = a.get("seed", 20261218);
    let g = Geom::new(d, n).unwrap();
    let cons = g.chart_constraint(&vec![true; g.ctorus.link_count()], &[]);
    let t = &g.torus;
    let np = t.plaquette_count();
    let planes = t.plane_count();
    let has_free: Vec<bool> = (0..np)
        .map(|p| {
            let (mu, nu) = t.plane_directions(p % planes);
            t.plaquette_links(p / planes, mu, nu).iter().any(|&li| cons.is_free[li])
        })
        .collect();
    let n_fixed_geom = has_free.iter().filter(|&&b| !b).count();
    let n_fixed_indep = all_fixed_count_by_coordinates(&g);
    rep.check("A1 plaquettes without a free link", n_fixed_geom == n_fixed_indep, &format!("program count {n_fixed_geom}, independent count from coordinates {n_fixed_indep}, free-link plaquettes {}", np - n_fixed_geom));
    let mut work = Lattice::cold(&[n; 4], 0.0, 0, 0).unwrap();
    let mut outer = vec![ID; t.link_count()];
    let (mut s1, mut s2, mut s4) = (vec![0.0; np], vec![0.0; np], vec![0.0; np]);
    let mut fixed_dev = 0.0f64;
    for cfg in 0..configs {
        haar_links(&mut outer, mix(seed, cfg as u64));
        let chart = g.to_rooted(&outer).unwrap();
        work.links.copy_from_slice(&chart);
        let before = all_plaquettes(t, &work.links);
        let mut sw = 0;
        composite(&mut work, &cons.free, 0, mix(seed ^ 0xA1, cfg as u64), &mut sw, 0, false);
        let after = all_plaquettes(t, &work.links);
        for p in 0..np {
            if has_free[p] {
                s1[p] += after[p];
                s2[p] += after[p] * after[p];
                s4[p] += after[p].powi(4);
            } else {
                fixed_dev = fixed_dev.max((after[p] - before[p]).abs());
            }
        }
    }
    let nf = configs as f64;
    let mut zs = Vec::new();
    for p in 0..np {
        if !has_free[p] {
            continue;
        }
        let (m1, m2, m4) = (s1[p] / nf, s2[p] / nf, s4[p] / nf);
        zs.push(m1 / ((m2 - m1 * m1) / nf).sqrt());
        zs.push((m2 - 0.25) / ((m4 - m2 * m2) / nf).sqrt());
    }
    rep.family("A1 mean 0 and second moment 1/4 of every plaquette with a free link", &zs, 4.5);
    rep.check("A1 plaquettes without a free link are unchanged", fixed_dev == 0.0, &format!("max |change| {fixed_dev:e}"));
}

fn v_a_links(rep: &mut Report, a: &Args) {
    println!("== A2. beta = 0, single-link marks (D=4, N=4, all coarse links fixed, two inner copies)");
    let (d, n) = (4usize, 4usize);
    let configs: usize = a.get("configs", 4000);
    let seed: u64 = a.get("seed", 20261218);
    let g = Geom::new(d, n).unwrap();
    let ncoarse = g.ctorus.link_count();
    let cons = g.chart_constraint(&vec![true; ncoarse], &[]);
    let wrong = cons.free[cons.free.len() / 3];
    let cons_mut = g.chart_constraint(&vec![true; ncoarse], &[wrong]);
    let mut outer = vec![ID; g.torus.link_count()];
    let mut work = Lattice::cold(&[n; 4], 0.0, 0, 0).unwrap();
    let nl = cons.free.len();
    // per free link: sums of tau1*tau2, (tau1 tau2)^2, tau1^2, tau1^4
    let mut acc = vec![[0.0f64; 4]; nl];
    let mut acc_mut = [0.0f64; 2];
    for cfg in 0..configs {
        haar_links(&mut outer, mix(seed, cfg as u64));
        let chart = g.to_rooted(&outer).unwrap();
        let mut taus = [vec![0.0; nl], vec![0.0; nl]];
        for c in 0..2u64 {
            work.links.copy_from_slice(&chart);
            let mut sw = 0;
            composite(&mut work, &cons.free, 0, mix(mix(seed ^ 0xA2, cfg as u64), c), &mut sw, 0, false);
            for (j, &li) in cons.free.iter().enumerate() {
                taus[c as usize][j] = work.links[li].a[0];
            }
        }
        for j in 0..nl {
            let (x, y) = (taus[0][j], taus[1][j]);
            acc[j][0] += x * y;
            acc[j][1] += (x * y) * (x * y);
            acc[j][2] += x * x;
            acc[j][3] += x.powi(4);
        }
        // mutant: link `wrong` held fixed at its start value
        let tau_start = chart[wrong].a[0];
        let mut vals = [0.0; 2];
        for c in 0..2u64 {
            work.links.copy_from_slice(&chart);
            let mut sw = 0;
            composite(&mut work, &cons_mut.free, 0, mix(mix(seed ^ 0xA3, cfg as u64), c), &mut sw, 0, false);
            vals[c as usize] = work.links[wrong].a[0];
        }
        debug_assert!(vals[0] == tau_start && vals[1] == tau_start);
        acc_mut[0] += vals[0] * vals[1];
        acc_mut[1] += (vals[0] * vals[1]).powi(2);
    }
    let nf = configs as f64;
    let mut zs = Vec::new();
    for j in 0..nl {
        let (mp, mp2, m2, m4) = (acc[j][0] / nf, acc[j][1] / nf, acc[j][2] / nf, acc[j][3] / nf);
        zs.push(mp / ((mp2 - mp * mp) / nf).sqrt());
        zs.push((m2 - 0.25) / ((m4 - m2 * m2) / nf).sqrt());
    }
    rep.family("A2 E[tau1 tau2] = 0 and E[tau^2] = 1/4 on every free link", &zs, 4.5);
    let (mp, mp2) = (acc_mut[0] / nf, acc_mut[1] / nf);
    let z = mp / ((mp2 - mp * mp) / nf).sqrt();
    println!("   mutant link {wrong}: E[tau1 tau2] = {mp:.5} (expected 1/4 for a wrongly fixed link)");
    rep.control("A2 mutation: one free link wrongly held fixed", &[z]);
}

fn v_a_coarse(rep: &mut Report, a: &Args) {
    println!("== A3. beta = 0, coarse links in T built from free fine links (D=4, N=8, n'=2, k=2)");
    let configs: usize = a.get("configs", 1500);
    let seed: u64 = a.get("seed", 20261218);
    let g = Geom::new(4, 8).unwrap();
    let cd = ClassData::new(&g, 2, 2).unwrap();
    let mut outer = vec![ID; g.torus.link_count()];
    let mut work = Lattice::cold(&[8; 4], 0.0, 0, 0).unwrap();
    for kind in [Kind::F, Kind::G, Kind::H] {
        let cons = match kind {
            Kind::F => &cd.cons_f,
            Kind::G => &cd.cons_g,
            Kind::H => &cd.cons_h,
        };
        let nt = cd.t_list.len();
        let mut acc = vec![[0.0f64; 3]; nt];
        let mut outside_ok = true;
        for cfg in 0..configs {
            haar_links(&mut outer, mix(seed, cfg as u64));
            let start = if kind == Kind::G { g.to_rooted(&outer).unwrap() } else { outer.clone() };
            work.links.copy_from_slice(&start);
            let mut sw = 0;
            composite(&mut work, &cons.free, 0, mix(seed ^ 0xA4, cfg as u64), &mut sw, kind.code() as u32, false);
            for (j, &cid) in cd.t_list.iter().enumerate() {
                let x = g.coarse_value(&work.links, cid).a[0];
                acc[j][0] += x;
                acc[j][1] += x * x;
                acc[j][2] += x.powi(4);
            }
            for cid in 0..g.ctorus.link_count() {
                if !cd.t_mask[cid] {
                    let (w0, w1) = (g.coarse_value(&start, cid), g.coarse_value(&work.links, cid));
                    outside_ok &= (0..4).all(|i| w0.a[i] == w1.a[i]);
                }
            }
        }
        let nf = configs as f64;
        let mut zs = Vec::new();
        for j in 0..nt {
            let (m1, m2, m4) = (acc[j][0] / nf, acc[j][1] / nf, acc[j][2] / nf);
            // the mean has variance E a0^2 = 1/4, so use the estimated variance of the mean
            zs.push(m1 / ((m2 - m1 * m1) / nf).sqrt());
            zs.push((m2 - 0.25) / ((m4 - m2 * m2) / nf).sqrt());
        }
        rep.family(&format!("A3 kind {} coarse links of T: mean 0, second moment 1/4 ({nt} links)", kind.letter()), &zs, 4.5);
        rep.check(&format!("A3 kind {} coarse links outside T unchanged", kind.letter()), outside_ok, "coarse products bitwise equal to the start values");
    }
}

fn v_a_null(rep: &mut Report, a: &Args) {
    println!("== A4. beta = 0 pipeline null test (D=4, N=8, n'=2, five classes)");
    let mut p = Params::from_args(&Args::parse(&[]));
    p.n = 8;
    p.beta = 0.0;
    p.nprime = 2;
    p.classes = vec![0, 1, 2, 3, 4];
    p.copies = 2;
    p.checkpoints = vec![1, 2];
    p.or_count = 0;
    p.burn = 0;
    p.separation = 1;
    p.configs = a.get("configs", 600);
    p.kinds = vec![Kind::F, Kind::G, Kind::H];
    p.seed = a.get("seed", 20261218);
    let mut sink = MemSink { recs: vec![] };
    run_pipeline(&p, &mut sink).unwrap();
    let rows = summarize(&sink.recs);
    let mut z_vo = Vec::new();
    let mut z_vcc = Vec::new();
    let mut z_g = Vec::new();
    for r in &rows {
        let (m, s) = mean_se(&r.v_o);
        z_vo.push(zval(m, 0.25, s));
        let (m, s) = mean_se(&r.v_cc);
        z_vcc.push(zval(m, 0.25, s));
        let (m, s) = mean_se(&r.gm);
        z_g.push(zval(m, 0.0, s));
    }
    rep.family("A4 V_O = 1/4 for every class, conditioning and checkpoint", &z_vo, 4.5);
    rep.family("A4 V_CC = 1/4 for every class, conditioning and checkpoint", &z_vcc, 4.5);
    rep.family("A4 mean of g_P over copies = 0", &z_g, 4.5);
    // paired differences F - G and F - H of V_O: ratios vanish at beta = 0
    let mut z_diff = Vec::new();
    for rf in rows.iter().filter(|r| r.kind == Kind::F.code()) {
        for other in [Kind::G, Kind::H] {
            let ro = rows.iter().find(|r| r.class == rf.class && r.s == rf.s && r.kind == other.code()).unwrap();
            let diff: Vec<f64> = rf.v_o.iter().zip(&ro.v_o).map(|(x, y)| x - y).collect();
            let (m, s) = mean_se(&diff);
            z_diff.push(zval(m, 0.0, s));
        }
    }
    rep.family("A4 paired V_F - V_G and V_F - V_H = 0 (ratios 1 - V_F/V_G vanish)", &z_diff, 4.5);
    print_summary(&rows);
}

fn v_b_integrity(rep: &mut Report, a: &Args) {
    println!("== B. constraint integrity (bitwise)");
    let seed: u64 = a.get("seed", 20261218);
    let outer_configs: usize = a.get("configs", 5);
    struct Case<'a> {
        name: String,
        g: &'a Geom,
        cons: Constraint,
        chart: bool,
        fixed_coarse: Vec<bool>,
        beta: f64,
    }
    let g4 = Geom::new(4, 4).unwrap();
    let g8 = Geom::new(4, 8).unwrap();
    let cd = ClassData::new(&g8, 2, 2).unwrap();
    let mut cases: Vec<Case> = Vec::new();
    for beta in [0.0, 2.4] {
        let fixed = vec![true; g4.ctorus.link_count()];
        cases.push(Case { name: format!("chart all coarse fixed, N=4, beta={beta}"), g: &g4, cons: g4.chart_constraint(&fixed, &[]), chart: true, fixed_coarse: fixed, beta });
    }
    let fixed_t: Vec<bool> = cd.t_mask.iter().map(|&t| !t).collect();
    cases.push(Case { name: "chart G, N=8 n'=2 k=2, beta=2.4".into(), g: &g8, cons: g8.chart_constraint(&fixed_t, &[]), chart: true, fixed_coarse: fixed_t.clone(), beta: 2.4 });
    cases.push(Case { name: "mask F, N=8 n'=2 k=2, beta=2.4".into(), g: &g8, cons: g8.cube_mask(&cd.vprime), chart: false, fixed_coarse: fixed_t.clone(), beta: 2.4 });
    cases.push(Case { name: "frozen paths H, N=8 n'=2 k=2, beta=2.4".into(), g: &g8, cons: g8.path_frozen(&fixed_t), chart: false, fixed_coarse: fixed_t.clone(), beta: 2.4 });
    for case in cases {
        let g = case.g;
        let dims = vec![g.n; g.d];
        let mut outer = Lattice::hot(&dims, case.beta, 99, 0).unwrap();
        outer.threads = 1;
        let mut work = Lattice::cold(&dims, case.beta, 0, 0).unwrap();
        let mut violations = 0usize;
        let mut sweeps_checked = 0usize;
        for cfg in 0..outer_configs {
            for _ in 0..20 {
                outer.update(2);
            }
            let start = if case.chart { g.to_rooted(&outer.links).unwrap() } else { outer.links.clone() };
            work.links.copy_from_slice(&start);
            let seedc = mix(seed, cfg as u64);
            let mut sw = 0u32;
            for step in 0..9 {
                // composites of one heat bath and two over-relaxations
                let mv = if step % 3 == 0 { Move::HeatBath } else { Move::OverRelax };
                let before = work.links.clone();
                sweep(&mut work, &case.cons.free, mv, seedc, sw, 0);
                sw += 1;
                sweeps_checked += 1;
                // (i) non-free links bitwise unchanged since the start
                for li in 0..start.len() {
                    if !case.cons.is_free[li] && !same_bits(work.links[li], start[li]) {
                        violations += 1;
                    }
                    if (work.links[li].norm_sq() - 1.0).abs() > 1e-12 {
                        violations += 1;
                    }
                }
                if case.chart {
                    for li in 0..start.len() {
                        if g.is_forest(li) && !same_bits(work.links[li], ID) {
                            violations += 1;
                        }
                    }
                    for cid in 0..g.ctorus.link_count() {
                        if case.fixed_coarse[cid] {
                            let (w0, w1) = (g.coarse_value(&start, cid), g.coarse_value(&work.links, cid));
                            if (0..4).any(|i| w0.a[i] != w1.a[i]) {
                                violations += 1;
                            }
                        }
                    }
                }
                if step == 0 {
                    // the links whose bits changed are exactly the free links
                    for li in 0..start.len() {
                        let changed = !same_bits(before[li], work.links[li]);
                        if changed != case.cons.is_free[li] {
                            violations += 1;
                        }
                    }
                }
            }
        }
        rep.check(&format!("B {}", case.name), violations == 0, &format!("{sweeps_checked} sweeps checked, free links {}, violations {violations}", case.cons.free.len()));
    }
}

// ----- stationarity samplers

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Samp {
    Existing,
    Mask,
    ChartEmpty,
    MaskBroken,
}

/// Time series of (mean a0, mean a0^2, (mean a0)^2) per composite update (heat bath + overrelax sweeps).
fn series(samp: Samp, d: usize, n: usize, beta: f64, burn: usize, meas: usize, seed: u64, or_count: usize) -> Vec<[f64; 3]> {
    let dims = vec![n; d];
    let mut lat = if samp == Samp::ChartEmpty { Lattice::cold(&dims, beta, seed, 0).unwrap() } else { Lattice::hot(&dims, beta, seed, 0).unwrap() };
    lat.threads = 1;
    let cons = match samp {
        Samp::Existing => None,
        Samp::Mask | Samp::MaskBroken => {
            let nlinks = lat.torus.link_count();
            Some(Constraint::new(vec![true; nlinks], "all"))
        }
        Samp::ChartEmpty => {
            let g = Geom::new(d, n).unwrap();
            Some(g.chart_constraint(&vec![false; g.ctorus.link_count()], &[]))
        }
    };
    let mut sw = 0u32;
    let mut out = Vec::with_capacity(meas);
    for i in 0..burn + meas {
        match &cons {
            None => lat.update(or_count),
            Some(c) => composite(&mut lat, &c.free, or_count, seed ^ 0xC0DE, &mut sw, 0, samp == Samp::MaskBroken),
        }
        if i % 100 == 99 {
            // re-unitarize only links that are free (all of them here except forest links of the chart, which are exact)
            for u in lat.links.iter_mut() {
                if (u.norm_sq() - 1.0).abs() > 1e-13 {
                    *u = u.normalized();
                }
            }
        }
        if i >= burn {
            let pl = all_plaquettes(&lat.torus, &lat.links);
            let m1 = pl.iter().sum::<f64>() / pl.len() as f64;
            let m2 = pl.iter().map(|x| x * x).sum::<f64>() / pl.len() as f64;
            out.push([m1, m2, m1 * m1]);
        }
    }
    out
}

fn series_stats(s: &[[f64; 3]]) -> [(f64, f64); 3] {
    let mut res = [(0.0, 0.0); 3];
    let nb = 40usize;
    let len = s.len() / nb;
    for (j, r) in res.iter_mut().enumerate() {
        let means: Vec<f64> = (0..nb).map(|b| s[b * len..(b + 1) * len].iter().map(|x| x[j]).sum::<f64>() / len as f64).collect();
        *r = mean_se(&means);
    }
    res
}

fn v_c_exact2d(rep: &mut Report, a: &Args) {
    println!("== C1. exact two-dimensional torus, D=2, N=4 (V = 16 plaquettes)");
    let meas: usize = a.get("meas", 200000);
    let burn: usize = a.get("burn", 2000);
    let seed: u64 = a.get("seed", 20261218);
    // derivative formulas against finite differences
    let mut worst = 0.0f64;
    for beta in [0.5, 1.5, 3.0] {
        for n in 1..6u32 {
            let h = 1e-4;
            let fd1 = (exact::b(n, beta + h) - exact::b(n, beta - h)) / (2.0 * h);
            let fd2 = (exact::b(n, beta + h) - 2.0 * exact::b(n, beta) + exact::b(n, beta - h)) / (h * h);
            worst = worst.max(((fd1 - exact::b1(n, beta)) / fd1).abs()).max(((fd2 - exact::b2(n, beta)) / fd2).abs());
        }
    }
    rep.check("C1 derivative formulas b', b'' against central differences", worst < 1e-5, &format!("max relative difference {worst:.2e}"));
    for beta in [0.5, 1.5, 3.0] {
        let (m1, mp, ms) = exact::torus_moments(beta, 16);
        let lib = torus_plaquette_2d(beta, 16);
        rep.check(&format!("C1 exact <a0> agrees with character::torus_plaquette_2d, beta={beta}"), (m1 - lib).abs() < 1e-12, &format!("{m1:.12} vs {lib:.12}"));
        let v = 16.0;
        let refs = [m1, ms, ms / v + (v - 1.0) / v * mp];
        for (samp, name) in [(Samp::Existing, "existing Lattice::update"), (Samp::Mask, "constrained, nothing fixed"), (Samp::ChartEmpty, "constrained, chart, no coarse link fixed")] {
            let s = series(samp, 2, 4, beta, burn, meas, mix(seed, beta.to_bits()), 1);
            let st = series_stats(&s);
            let mut zs = Vec::new();
            for j in 0..3 {
                zs.push(zval(st[j].0, refs[j], st[j].1));
            }
            println!("   beta={beta} {name}: <a0> {:.6}+-{:.6} (exact {:.6}), <a0^2> {:.6}+-{:.6} (exact {:.6}), <S1^2> {:.7}+-{:.7} (exact {:.7})", st[0].0, st[0].1, refs[0], st[1].0, st[1].1, refs[1], st[2].0, st[2].1, refs[2]);
            rep.family(&format!("C1 beta={beta} {name}"), &zs, 4.5);
        }
        if beta == 1.5 {
            let s = series(Samp::MaskBroken, 2, 4, beta, burn, meas, mix(seed, 99), 1);
            let st = series_stats(&s);
            let zs: Vec<f64> = (0..3).map(|j| zval(st[j].0, refs[j], st[j].1)).collect();
            println!("   beta={beta} broken heat bath: <a0> {:.6} (exact {:.6})", st[0].0, refs[0]);
            rep.control("C1 negative control: heat bath without the accept step", &zs);
        }
    }
}

fn v_c_tiny4d(rep: &mut Report, a: &Args) {
    println!("== C2. four-dimensional tiny tori: constrained sampler against the existing heat bath");
    let seed: u64 = a.get("seed", 20261218);
    for (n, meas) in [(2usize, a.get("meas2", 200000usize)), (4, a.get("meas4", 40000usize))] {
        for beta in [1.0, 2.4] {
            let base = series_stats(&series(Samp::Existing, 4, n, beta, 2000, meas, mix(seed, 1 + n as u64), 1));
            let mut samplers = vec![(Samp::Mask, "constrained, nothing fixed")];
            if n >= 4 {
                samplers.push((Samp::ChartEmpty, "constrained, chart, no coarse link fixed"));
            }
            for (samp, name) in samplers {
                let st = series_stats(&series(samp, 4, n, beta, 2000, meas, mix(seed, 100 + n as u64), 1));
                let zs: Vec<f64> = (0..3).map(|j| zval(st[j].0 - base[j].0, 0.0, (st[j].1.powi(2) + base[j].1.powi(2)).sqrt())).collect();
                println!("   N={n} beta={beta} {name}: <a0> {:.6}+-{:.6} vs existing {:.6}+-{:.6}; <a0^2> {:.6} vs {:.6}; <S1^2> {:.7} vs {:.7}", st[0].0, st[0].1, base[0].0, base[0].1, st[1].0, base[1].0, st[2].0, base[2].0);
                rep.family(&format!("C2 N={n} beta={beta} {name} against the existing sampler"), &zs, 4.5);
            }
        }
    }
}

fn v_c_conditional2d(rep: &mut Report, a: &Args) {
    println!("== C3. exact conditional law of the chart, D=2");
    let meas: usize = a.get("meas", 400000);
    let seed: u64 = a.get("seed", 20261218);
    // (name, N, beta, free coarse link (y, 0) of the strip, mutate)
    let cases: Vec<(&str, usize, f64, Option<[usize; 2]>, bool)> = vec![
        ("case 1: N=4 beta=1, all coarse links fixed", 4, 1.0, None, false),
        ("case 1: N=4 beta=3, all coarse links fixed", 4, 3.0, None, false),
        ("case 2: N=6 beta=2, one coarse link free (two-cell strip)", 6, 2.0, Some([1, 1]), false),
        ("control: N=4 beta=3 with one free link wrongly fixed at the identity", 4, 3.0, None, true),
    ];
    for (name, n, beta, freecoarse, mutate) in cases {
        let g = Geom::new(2, n).unwrap();
        let ncoarse = g.ctorus.link_count();
        let mut fixed = vec![true; ncoarse];
        let mut free_cid = None;
        if let Some(y) = freecoarse {
            let cs = g.ctorus.site_index(&y);
            let cid = g.ctorus.link_index(cs, 0);
            fixed[cid] = false;
            free_cid = Some(cid);
        }
        let mut cons = g.chart_constraint(&fixed, &[]);
        if mutate {
            let wrong = cons.free[cons.free.len() / 2];
            cons = g.chart_constraint(&fixed, &[wrong]);
        }
        // fixed coarse values: Haar from a fixed seed
        let w: Vec<Q> = (0..ncoarse).map(|cid| su2::haar(&mut Stream::new(seed, 3, cid as u32, 0))).collect();
        let mut start = vec![ID; g.torus.link_count()];
        for cid in 0..ncoarse {
            if fixed[cid] {
                start[g.paths[cid][1]] = w[cid];
            }
        }
        // units of plaquettes (blocks) and their exact conditional moments
        let l = g.l;
        let cell_plaq = |ys: [usize; 2]| -> Vec<usize> {
            let mut v = Vec::new();
            for da in 0..2 {
                for db in 0..2 {
                    let site = g.torus.site_index(&[2 * ys[0] + da, 2 * ys[1] + db]);
                    v.push(g.torus.plaquette_index(site, 0, 1));
                }
            }
            v
        };
        let mut units: Vec<(Vec<usize>, f64)> = Vec::new(); // (plaquettes, a0 of boundary holonomy)
        let mut in_strip = vec![false; l * l];
        let mut strip_cells = Vec::new();
        if let Some(cid) = free_cid {
            // the free coarse link (y,0) is the top of cell y - e1 and the bottom of cell y
            let cs = cid / 2;
            let y = g.ctorus.site_coordinates(cs);
            let below = [y[0], (y[1] + l - 1) % l];
            strip_cells = vec![below, [y[0], y[1]]];
            for c in &strip_cells {
                in_strip[c[0] + l * c[1]] = true;
            }
            // boundary holonomy of the strip with ya = below
            let cl = |yy: [usize; 2], nu: usize| w[g.ctorus.link_index(g.ctorus.site_index(&[yy[0] % l, yy[1] % l]), nu)];
            let ya = below;
            let v = cl(ya, 0)
                .mul(cl([ya[0] + 1, ya[1]], 1))
                .mul(cl([ya[0] + 1, ya[1] + 1], 1))
                .mul(cl([ya[0], ya[1] + 2], 0).conj())
                .mul(cl([ya[0], ya[1] + 1], 1).conj())
                .mul(cl(ya, 1).conj());
            let mut pl = cell_plaq(strip_cells[0]);
            pl.extend(cell_plaq(strip_cells[1]));
            units.push((pl, v.half_trace()));
        }
        for y1 in 0..l {
            for y0 in 0..l {
                if in_strip[y0 + l * y1] {
                    continue;
                }
                let cs = g.ctorus.site_index(&[y0, y1]);
                let pid = g.ctorus.plaquette_index(cs, 0, 1);
                units.push((cell_plaq([y0, y1]), g.coarse_trace(&start, pid)));
            }
        }
        let np = g.torus.plaquette_count();
        let mut pairs: Vec<(usize, usize, usize)> = Vec::new(); // (unit, p, q)
        let mut unit_of = vec![0usize; np];
        for (ui, (pl, _)) in units.iter().enumerate() {
            for (i, &p) in pl.iter().enumerate() {
                unit_of[p] = ui;
                for &q in &pl[i + 1..] {
                    pairs.push((ui, p, q));
                }
            }
        }
        let exact_u: Vec<(f64, f64, f64)> = units.iter().map(|(pl, c)| exact::block_moments(beta, pl.len() as i32, *c)).collect();
        // chain
        let mut lat = Lattice::cold(&vec![n; 2], beta, 0, 0).unwrap();
        lat.links.copy_from_slice(&start);
        let n_obs = 2 * np + pairs.len();
        let mut bt = Batches::new(n_obs, meas, 40);
        let mut sw = 0u32;
        let cseed = mix(seed, n as u64 + beta.to_bits());
        for i in 0..500 + meas {
            composite(&mut lat, &cons.free, 1, cseed, &mut sw, 0, false);
            if i >= 500 {
                let pl = all_plaquettes(&lat.torus, &lat.links);
                let mut obs = Vec::with_capacity(n_obs);
                obs.extend_from_slice(&pl);
                obs.extend(pl.iter().map(|x| x * x));
                obs.extend(pairs.iter().map(|&(_, p, q)| pl[p] * pl[q]));
                bt.add(&obs);
            }
        }
        let mut zs = Vec::new();
        for p in 0..np {
            let (m, s) = bt.mean_se(p);
            zs.push(zval(m, exact_u[unit_of[p]].0, s));
            let (m, s) = bt.mean_se(np + p);
            zs.push(zval(m, exact_u[unit_of[p]].2, s));
        }
        for (j, &(ui, _, _)) in pairs.iter().enumerate() {
            let (m, s) = bt.mean_se(2 * np + j);
            zs.push(zval(m, exact_u[ui].1, s));
        }
        let (m0, _) = bt.mean_se(0);
        println!("   {name}: plaquette 0 mean {:.6} (exact {:.6}); {} units, {} comparisons", m0, exact_u[unit_of[0]].0, units.len(), zs.len());
        if mutate {
            rep.control(&format!("C3 {name}"), &zs);
        } else {
            rep.family(&format!("C3 {name}"), &zs, 4.5);
        }
    }
}

fn v_d_strong(rep: &mut Report, a: &Args) {
    println!("== D. small coupling");
    let seed: u64 = a.get("seed", 20261218);
    for beta in [0.05f64, 0.1] {
        let ratio = bessel_i(2, beta) / bessel_i(1, beta);
        let series_val = beta / 4.0 - beta.powi(3) / 96.0 + beta.powi(5) / 1536.0;
        rep.check(&format!("D1 I_2/I_1 series at beta={beta}"), (ratio - series_val).abs() <= 1e-10, &format!("I_2/I_1 = {ratio:.15}, series {series_val:.15}, difference {:.2e}", ratio - series_val));
    }
    let beta = 0.05f64;
    let reference = beta / 4.0 - beta.powi(3) / 96.0;
    let meas: usize = a.get("meas", 300000);
    for (samp, name) in [(Samp::Existing, "existing Lattice::update"), (Samp::ChartEmpty, "constrained, chart, no coarse link fixed")] {
        let st = series_stats(&series(samp, 4, 4, beta, 2000, meas, mix(seed, 5), 1));
        println!("   beta=0.05 {name}: <a0> = {:.7} +- {:.7}; beta/4 = {:.7}; beta/4 - beta^3/96 = {:.7}", st[0].0, st[0].1, beta / 4.0, reference);
        rep.compare(&format!("D3 {name}"), st[0].0, reference, st[0].1, 4.0);
    }
    // tower: inner chart sampler with all coarse links fixed, started from outer configurations
    let configs: usize = a.get("configs", 40000);
    let g = Geom::new(4, 4).unwrap();
    let cons = g.chart_constraint(&vec![true; g.ctorus.link_count()], &[]);
    let mut outer = Lattice::hot(&[4; 4], beta, mix(seed, 6), 0).unwrap();
    outer.threads = 1;
    let mut work = Lattice::cold(&[4; 4], beta, 0, 0).unwrap();
    for _ in 0..2000 {
        outer.update(1);
    }
    let mut vals = Vec::with_capacity(configs);
    let mut outer_vals = Vec::with_capacity(configs);
    for cfg in 0..configs {
        outer.update(1);
        outer.update(1);
        let chart = g.to_rooted(&outer.links).unwrap();
        outer_vals.push(outer.plaquette());
        work.links.copy_from_slice(&chart);
        let mut sw = 0;
        for _ in 0..3 {
            composite(&mut work, &cons.free, 0, mix(seed ^ 0xD, cfg as u64), &mut sw, 0, false);
        }
        vals.push(work.plaquette());
    }
    let (m, s) = mean_se(&vals);
    let (mo, so) = mean_se(&outer_vals);
    println!("   tower: inner after 3 composites {m:.7} +- {s:.7}; outer {mo:.7} +- {so:.7}");
    rep.compare("D3 tower, inner chart sampler (all coarse links fixed) started from outer configurations", m, reference, s, 4.0);
}

fn v_e_repro(rep: &mut Report, a: &Args) {
    println!("== E. reproducibility and format");
    let mut p = Params::from_args(&Args::parse(&[]));
    p.n = 4;
    p.beta = 2.4;
    p.nprime = 2;
    p.classes = vec![0, 2];
    p.copies = 2;
    p.checkpoints = vec![3, 6];
    p.burn = 20;
    p.separation = 3;
    p.configs = a.get("configs", 4);
    p.kinds = vec![Kind::F, Kind::G, Kind::H];
    p.seed = 7;
    let text = |p: &Params| {
        let mut buf = Vec::new();
        run_pipeline(p, &mut TextSink { w: &mut buf }).unwrap();
        buf
    };
    let bin = |p: &Params| {
        let mut buf = Vec::new();
        run_pipeline(p, &mut BinSink { w: &mut buf }).unwrap();
        buf
    };
    let (t1, t2) = (text(&p), text(&p));
    let (b1, b2) = (bin(&p), bin(&p));
    rep.check("E same seed, text output byte-identical", t1 == t2, &format!("{} bytes", t1.len()));
    rep.check("E same seed, binary output byte-identical", b1 == b2, &format!("{} bytes", b1.len()));
    let mut q = p.clone();
    q.seed = 8;
    rep.check("E different seed gives different output", text(&q) != t1, "outputs differ");
    let (_, rt) = parse_stream(&t1).unwrap();
    let (_, rb) = parse_stream(&b1).unwrap();
    rep.check("E text and binary decode to the same records, bit for bit", rt == rb && !rt.is_empty(), &format!("{} records", rt.len()));
    // invariance under the number of outer configurations asked for: the first configurations agree
    let mut p2 = p.clone();
    p2.configs = p.configs + 2;
    let (_, rl) = parse_stream(&text(&p2)).unwrap();
    let prefix_equal = rl.iter().take(rt.len()).zip(&rt).all(|(x, y)| x == y);
    rep.check("E a longer run starts with the shorter run", prefix_equal, "first records identical");
}

fn v_f_equivalence(rep: &mut Report, a: &Args) {
    println!("== F. equivalence of the two coarse conditionings and ordering (D=4, N=4, n'=2)");
    for beta in [1.0f64, 2.4] {
        let mut p = Params::from_args(&Args::parse(&[]));
        p.n = 4;
        p.beta = beta;
        p.nprime = 2;
        p.classes = vec![0, 2];
        p.copies = 2;
        p.checkpoints = vec![30, 60];
        p.burn = 500;
        p.separation = 10;
        p.configs = a.get("configs", 600);
        p.kinds = vec![Kind::F, Kind::G, Kind::H];
        p.seed = a.get("seed", 20261218) + beta.to_bits() % 1000;
        let mut sink = MemSink { recs: vec![] };
        run_pipeline(&p, &mut sink).unwrap();
        let rows = summarize(&sink.recs);
        print_summary(&rows);
        let find = |class: u8, kind: Kind, s: u32| rows.iter().find(|r| r.class == class && r.kind == kind.code() && r.s == s).unwrap();
        let mut z_gh_o = Vec::new();
        let mut z_gh_cc = Vec::new();
        let mut z_s = Vec::new();
        let mut z_order = Vec::new();
        for class in [0u8, 2] {
            for s in [30u32, 60] {
                let (g, h, f) = (find(class, Kind::G, s), find(class, Kind::H, s), find(class, Kind::F, s));
                let d_o: Vec<f64> = g.v_o.iter().zip(&h.v_o).map(|(x, y)| x - y).collect();
                let d_cc: Vec<f64> = g.v_cc.iter().zip(&h.v_cc).map(|(x, y)| x - y).collect();
                let (m, se) = mean_se(&d_o);
                z_gh_o.push(zval(m, 0.0, se));
                let (m, se) = mean_se(&d_cc);
                z_gh_cc.push(zval(m, 0.0, se));
                let d_f: Vec<f64> = f.v_o.iter().zip(&g.v_o).map(|(x, y)| x - y).collect();
                let (m, se) = mean_se(&d_f);
                z_order.push(zval(m, 0.0, se));
            }
            for kind in [Kind::G, Kind::H] {
                let (r30, r60) = (find(class, kind, 30), find(class, kind, 60));
                let d: Vec<f64> = r30.v_o.iter().zip(&r60.v_o).map(|(x, y)| x - y).collect();
                let (m, se) = mean_se(&d);
                z_s.push(zval(m, 0.0, se));
            }
        }
        rep.family(&format!("F beta={beta} V_O(G chart) - V_O(H frozen paths) = 0"), &z_gh_o, 4.5);
        rep.family(&format!("F beta={beta} V_CC(G chart) - V_CC(H frozen paths) = 0"), &z_gh_cc, 4.5);
        rep.family(&format!("F beta={beta} s=30 and s=60 agree for G and H"), &z_s, 4.5);
        let worst = z_order.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        rep.check(&format!("F beta={beta} ordering V_F <= V_G"), worst <= 4.5, &format!("largest z of V_F - V_G is {worst:+.2} (a failure needs a large positive value)"));
    }
}

fn cmd_validate(a: &Args) {
    let which = a.rest.first().cloned().unwrap_or_else(|| "all".into());
    let mut rep = Report { pass: 0, fail: 0 };
    let t0 = Instant::now();
    let all = which == "all";
    let run = |name: &str| all || which == name;
    if run("geometry") {
        v_geometry(&mut rep, a);
    }
    if run("a-plaquettes") {
        v_a_plaquettes(&mut rep, a);
    }
    if run("a-links") {
        v_a_links(&mut rep, a);
    }
    if run("a-coarse") {
        v_a_coarse(&mut rep, a);
    }
    if run("a-null") {
        v_a_null(&mut rep, a);
    }
    if run("b-integrity") {
        v_b_integrity(&mut rep, a);
    }
    if run("c-exact2d") {
        v_c_exact2d(&mut rep, a);
    }
    if run("c-tiny4d") {
        v_c_tiny4d(&mut rep, a);
    }
    if run("c-conditional2d") {
        v_c_conditional2d(&mut rep, a);
    }
    if run("d-strong") {
        v_d_strong(&mut rep, a);
    }
    if run("e-repro") {
        v_e_repro(&mut rep, a);
    }
    if run("f-equivalence") {
        v_f_equivalence(&mut rep, a);
    }
    println!("SUMMARY {which}: {} passed, {} failed, {:.1} s", rep.pass, rep.fail, t0.elapsed().as_secs_f64());
    if rep.fail > 0 {
        std::process::exit(1);
    }
}

// ---------------------------------------------------------------------------------------------------------------
// timing

fn cmd_bench(a: &Args) {
    let beta: f64 = a.get("beta", 2.4);
    let reps: usize = a.get("reps", 3);
    println!("# timing of composite updates (heat bath, no overrelaxation), one core; no observable recorded");
    println!("# side cube class conditioning free_links ms_per_composite ns_per_link_update");
    for (n, nprime) in [(8usize, 2usize), (12, 4), (12, 2)] {
        let g = Geom::new(4, n).unwrap();
        let dims = vec![n; 4];
        let mut outer = Lattice::hot(&dims, beta, 5, 0).unwrap();
        outer.threads = 1;
        for _ in 0..5 {
            outer.update(0);
        }
        let mut work = Lattice::cold(&dims, beta, 0, 0).unwrap();
        let chart = g.to_rooted(&outer.links).unwrap();
        let t = Instant::now();
        for _ in 0..reps {
            outer.update(0);
        }
        let ms = t.elapsed().as_secs_f64() * 1e3 / reps as f64;
        println!("{n} - - outer(Lattice::update, one core) {} {:.2} {:.0}", g.torus.link_count(), ms, ms * 1e6 / g.torus.link_count() as f64);
        for k in [0usize, 2, 4] {
            let cd = ClassData::new(&g, nprime, k).unwrap();
            for (kind, cons, start) in [(Kind::F, &cd.cons_f, &outer.links), (Kind::G, &cd.cons_g, &chart), (Kind::H, &cd.cons_h, &outer.links)] {
                if k != 2 && kind != Kind::F {
                    continue;
                }
                work.links.copy_from_slice(start);
                let mut sw = 0;
                composite(&mut work, &cons.free, 0, 1, &mut sw, 0, false);
                let t = Instant::now();
                for _ in 0..reps {
                    composite(&mut work, &cons.free, 0, 1, &mut sw, 0, false);
                }
                let ms = t.elapsed().as_secs_f64() * 1e3 / reps as f64;
                println!("{n} {nprime} {k} {} {} {:.2} {:.0}", kind.letter(), cons.free.len(), ms, ms * 1e6 / cons.free.len() as f64);
            }
        }
    }
}

fn main() {
    let argv: Vec<String> = std::env::args().collect();
    if argv.len() >= 2 && argv[1] == "run" {
        eprintln!("# command: {}", argv.join(" "));
    } else {
        println!("# command: {}", argv.join(" "));
    }
    if argv.len() < 2 {
        eprintln!("usage: ym_m2s_sampler run|summary|bench|validate [--key value ...]; see the header of the source");
        std::process::exit(2);
    }
    let a = Args::parse(&argv[2..]);
    let result = match argv[1].as_str() {
        "run" => cmd_run(&a),
        "summary" => cmd_summary(&a),
        "bench" => {
            cmd_bench(&a);
            Ok(())
        }
        "validate" => {
            cmd_validate(&a);
            Ok(())
        }
        other => Err(format!("unknown command {other}")),
    };
    if let Err(e) = result {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}
