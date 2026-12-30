//! YM-GLUE8s control A: the chessboard step in two dimensions, tested on the Ising model by exact
//! transfer. Standard library only. Registration: ledger/evidence/YM-GLUE8s/REGISTRATION.md, part A.
//!
//! Torus n_1 x n_2 with sites (x, y). A row is the set of the n_2 sites of fixed x, stored as a word
//! whose bit y is 1 for spin +1; the transfer runs along x. The local site (i, j) of a closed tile
//! of side a is bit i + (a + 1) j of the tile configuration, and an event is a table over the tile
//! configurations. Every sum is computed from its definition: each slab of tiles gets the kernel of
//! its own pattern, and no symmetry or positivity of the kernels is used.
//!
//! Run without arguments for the registered output. `--list` also prints every family of (A3);
//! `--deep` adds an enumeration on the torus 8 x 4 that uses no transfer (about ten seconds more).

use std::f64::consts::PI;
use std::time::Instant;

/// The registered parameters (K, h).
const PARAMETERS: [(f64, f64); 4] = [(0.3, 0.0), (0.6, 0.0), (-0.4, 0.0), (0.3, 0.2)];
/// Tolerance of every comparison, on the difference of logarithms (relative 1e-10).
const TOLERANCE: f64 = 1e-10;
/// Families of positions for each torus, parameter set and event, and how many must be mixed.
const FAMILIES: usize = 40;
const MIXED_REQUIRED: usize = 10;
/// Points in each direction of the midpoint rule for Onsager's pressure.
const ONSAGER_GRID: usize = 2000;

/// SplitMix64.
struct Generator {
    state: u64,
}

impl Generator {
    fn new(seed: u64) -> Self {
        Generator { state: seed }
    }

    fn next(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut value = self.state;
        value = (value ^ (value >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        value ^ (value >> 31)
    }

    /// Uniform in [0, 1), from the top 53 bits.
    fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Uniform in 0..bound, by rejection.
    fn below(&mut self, bound: usize) -> usize {
        let bound = bound as u64;
        let limit = u64::MAX - u64::MAX % bound;
        loop {
            let value = self.next();
            if value < limit {
                return (value % bound) as usize;
            }
        }
    }
}

fn random_event(size: usize, density: f64, seed: u64) -> Vec<bool> {
    let mut generator = Generator::new(seed);
    (0..size).map(|_| generator.uniform() < density).collect()
}

/// The registered events of a closed tile of side `side`, as tables over the tile configurations.
fn events(side: usize) -> Vec<(&'static str, Vec<bool>)> {
    if side == 2 {
        let center = 1usize << 4;
        vec![
            ("E1", (0..512usize).map(|c| c & center != 0 && (c & !center).count_ones() <= 3).collect()),
            ("E2", (0..512usize).map(|c| c & 1 == 1 && (c >> 8) & 1 == 0).collect()),
            ("E3", (0..512usize).map(|c| c == 0 || c == 511).collect()),
            ("E4", random_event(512, 0.3, 1)),
            ("E5", random_event(512, 0.5, 2)),
            ("E6", random_event(512, 0.1, 3)),
        ]
    } else {
        vec![
            ("F1", (0..16usize).map(|c| c & 1 == 1 && (c >> 3) & 1 == 0).collect()),
            ("F2", (0..16usize).map(|c| c.count_ones() == 3).collect()),
            ("F3", random_event(16, 0.4, 4)),
        ]
    }
}

/// Table of the reflected copy: the configurations c such that c composed with the reflection
/// (i -> a - i if `flip_first`, j -> a - j if `flip_second`) lies in the event.
fn reflected_copy(event: &[bool], side: usize, flip_first: bool, flip_second: bool) -> Vec<bool> {
    let edge = side + 1;
    (0..event.len())
        .map(|configuration| {
            let mut image = 0;
            for i in 0..edge {
                for j in 0..edge {
                    let from_i = if flip_first { side - i } else { i };
                    let from_j = if flip_second { side - j } else { j };
                    image |= ((configuration >> (from_i + edge * from_j)) & 1) << (i + edge * j);
                }
            }
            event[image]
        })
        .collect()
}

/// Table of the transposed event: the configurations whose transpose (i, j) -> (j, i) lies in it.
fn transposed(event: &[bool], side: usize) -> Vec<bool> {
    let edge = side + 1;
    (0..event.len())
        .map(|configuration| {
            let mut image = 0;
            for i in 0..edge {
                for j in 0..edge {
                    image |= ((configuration >> (j + edge * i)) & 1) << (i + edge * j);
                }
            }
            event[image]
        })
        .collect()
}

fn hexadecimal(table: &[bool]) -> String {
    table
        .chunks(4)
        .map(|chunk| {
            let digit: u32 = chunk.iter().enumerate().map(|(bit, &member)| (member as u32) << bit).sum();
            std::char::from_digit(digit, 16).unwrap()
        })
        .collect()
}

fn sign(word: usize, site: usize) -> i32 {
    2 * ((word >> site) & 1) as i32 - 1
}

/// Boltzmann factors of the rows of a torus of width `width`.
struct RowWeights {
    width: usize,
    states: usize,
    /// exp(K (bonds inside the row) + h (spins of the row)).
    row: Vec<f64>,
    /// exp(K (bonds between two consecutive rows)), at lower * states + upper.
    bond: Vec<f64>,
}

impl RowWeights {
    fn new(width: usize, coupling: f64, field: f64) -> Self {
        let states = 1usize << width;
        let row = (0..states)
            .map(|word| {
                let inner: i32 = (0..width).map(|site| sign(word, site) * sign(word, (site + 1) % width)).sum();
                let total: i32 = (0..width).map(|site| sign(word, site)).sum();
                (coupling * inner as f64 + field * total as f64).exp()
            })
            .collect();
        let mut bond = vec![0.0; states * states];
        for lower in 0..states {
            for upper in 0..states {
                let across: i32 = (0..width).map(|site| sign(lower, site) * sign(upper, site)).sum();
                bond[lower * states + upper] = (coupling * across as f64).exp();
            }
        }
        RowWeights { width, states, row, bond }
    }

    /// Transfer matrix of one row: the weight of the lower row and of the bonds to the upper row.
    fn transfer(&self) -> Vec<f64> {
        (0..self.states * self.states).map(|index| self.row[index / self.states] * self.bond[index]).collect()
    }
}

fn multiply(left: &[f64], right: &[f64], size: usize) -> Vec<f64> {
    let mut product = vec![0.0; size * size];
    for (i, target) in product.chunks_mut(size).enumerate() {
        for k in 0..size {
            let factor = left[i * size + k];
            if factor != 0.0 {
                for (slot, value) in target.iter_mut().zip(&right[k * size..(k + 1) * size]) {
                    *slot += factor * value;
                }
            }
        }
    }
    product
}

fn trace_of_product(left: &[f64], right: &[f64], size: usize) -> f64 {
    let mut total = 0.0;
    for i in 0..size {
        for j in 0..size {
            total += left[i * size + j] * right[j * size + i];
        }
    }
    total
}

/// Powers of one matrix, computed on demand: the power e is the product of the powers
/// e / 2 and e - e / 2.
struct Powers {
    size: usize,
    known: Vec<Option<Vec<f64>>>,
}

impl Powers {
    fn new(base: Vec<f64>, size: usize) -> Self {
        Powers { size, known: vec![None, Some(base)] }
    }

    fn prepare(&mut self, exponent: usize) {
        assert!(exponent >= 1);
        if exponent < self.known.len() && self.known[exponent].is_some() {
            return;
        }
        let low = exponent / 2;
        let high = exponent - low;
        self.prepare(low);
        self.prepare(high);
        let product = multiply(self.known[low].as_ref().unwrap(), self.known[high].as_ref().unwrap(), self.size);
        if self.known.len() <= exponent {
            self.known.resize(exponent + 1, None);
        }
        self.known[exponent] = Some(product);
    }

    /// Trace of the power `exponent`, without forming that power.
    fn trace(&mut self, exponent: usize) -> f64 {
        if exponent == 1 {
            let base = self.known[1].as_ref().unwrap();
            return (0..self.size).map(|i| base[i * self.size + i]).sum();
        }
        let low = exponent / 2;
        let high = exponent - low;
        self.prepare(low);
        self.prepare(high);
        trace_of_product(self.known[low].as_ref().unwrap(), self.known[high].as_ref().unwrap(), self.size)
    }
}

/// Configuration of the closed tile whose local row i is `rows[i]` and whose local column j is
/// the column (column + j) mod width of those rows.
fn tile_from_rows(rows: &[usize], column: usize, width: usize) -> usize {
    let edge = rows.len();
    let mut local = 0;
    for (i, row) in rows.iter().enumerate() {
        for j in 0..edge {
            local |= ((row >> ((column + j) % width)) & 1) << (i + edge * j);
        }
    }
    local
}

/// Kernel of one slab of closed tiles of side 1 (two rows): the weight of the lower row and of
/// the bonds to the upper row, on the pairs of rows for which tile J satisfies `tables[J]`.
fn slab_kernel_one(weights: &RowWeights, tables: &[Vec<bool>]) -> Vec<f64> {
    let (width, states) = (weights.width, weights.states);
    let mut kernel = vec![0.0; states * states];
    for lower in 0..states {
        for upper in 0..states {
            if (0..width).all(|column| tables[column][tile_from_rows(&[lower, upper], column, width)]) {
                kernel[lower * states + upper] = weights.row[lower] * weights.bond[lower * states + upper];
            }
        }
    }
    kernel
}

/// Kernel of one slab of closed tiles of side 2 (three rows), as a function of its lower and upper
/// rows: the sum over the middle row of the weight of the lower row, of the middle row and of the
/// two layers of bonds, restricted to the triples for which tile J (columns 2J, 2J + 1, 2J + 2)
/// satisfies `tables[J]`.
fn slab_kernel_two(weights: &RowWeights, tables: &[Vec<bool>]) -> Vec<f64> {
    let (width, states) = (weights.width, weights.states);
    let tiles = width / 2;
    // Restriction of a row to the three columns of a tile.
    let restricted: Vec<Vec<usize>> = (0..tiles)
        .map(|tile| {
            (0..states)
                .map(|row| (0..3).map(|j| ((row >> ((2 * tile + j) % width)) & 1) << j).sum())
                .collect()
        })
        .collect();
    // For the restrictions of the lower and upper rows: the allowed restrictions of the middle row.
    let middle: Vec<Vec<u8>> = (0..tiles)
        .map(|tile| {
            (0..64usize)
                .map(|pair| {
                    (0..8usize)
                        .filter(|&inner| tables[tile][tile_from_rows(&[pair / 8, inner, pair % 8], 0, 3)])
                        .map(|inner| 1u8 << inner)
                        .sum()
                })
                .collect()
        })
        .collect();
    // For a set of allowed restrictions: the set of middle rows, as a bit set over the rows.
    let rows_with: Vec<Vec<[u64; 4]>> = (0..tiles)
        .map(|tile| {
            (0..256usize)
                .map(|mask| {
                    let mut set = [0u64; 4];
                    for row in 0..states {
                        if (mask >> restricted[tile][row]) & 1 == 1 {
                            set[row / 64] |= 1u64 << (row % 64);
                        }
                    }
                    set
                })
                .collect()
        })
        .collect();
    // Weight of the bonds from the lower row to the middle row and of the middle row.
    let through: Vec<f64> = (0..states * states).map(|index| weights.bond[index] * weights.row[index % states]).collect();
    let mut kernel = vec![0.0; states * states];
    for lower in 0..states {
        for upper in 0..states {
            let mut set = [u64::MAX; 4];
            for tile in 0..tiles {
                let mask = middle[tile][restricted[tile][lower] * 8 + restricted[tile][upper]];
                for (word, other) in set.iter_mut().zip(&rows_with[tile][mask as usize]) {
                    *word &= other;
                }
            }
            let mut sum = 0.0;
            for (index, word) in set.iter().enumerate() {
                let mut bits = *word;
                while bits != 0 {
                    let inner = index * 64 + bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    // The bond factor is a symmetric function of its two rows by its definition.
                    sum += through[lower * states + inner] * weights.bond[upper * states + inner];
                }
            }
            kernel[lower * states + upper] = weights.row[lower] * sum;
        }
    }
    kernel
}

/// Sums of the weights of the configurations of the tori rows x width in which every tile of the
/// aligned tiling satisfies its copy of the event: the reflected copy (first index reversed in
/// slabs of odd index, second index reversed for tiles of odd index in the slab) or the event
/// itself. Trace of the product of the kernels of the slabs, each built from its own pattern.
fn pattern_sums(side: usize, weights: &RowWeights, event: &[bool], reflected: bool, rows: &[usize]) -> Vec<f64> {
    let tiles = weights.width / side;
    let kernel = |odd_slab: bool| {
        let tables: Vec<Vec<bool>> = (0..tiles)
            .map(|tile| if reflected { reflected_copy(event, side, odd_slab, tile % 2 == 1) } else { event.to_vec() })
            .collect();
        if side == 1 { slab_kernel_one(weights, &tables) } else { slab_kernel_two(weights, &tables) }
    };
    // Two consecutive slabs (even index, then odd index); the pattern repeats with this period.
    let period = multiply(&kernel(false), &kernel(true), weights.states);
    let mut powers = Powers::new(period, weights.states);
    rows.iter()
        .map(|&count| {
            assert!(count % (2 * side) == 0);
            powers.trace(count / (2 * side))
        })
        .collect()
}

/// Partition functions of the tori rows x width.
fn partition_sums(weights: &RowWeights, rows: &[usize]) -> Vec<f64> {
    let mut powers = Powers::new(weights.transfer(), weights.states);
    rows.iter().map(|&count| powers.trace(count)).collect()
}

/// Values on a list of tori (rows, width), computed width by width.
fn on_tori(tori: &[(usize, usize)], mut per_width: impl FnMut(usize, &[usize]) -> Vec<f64>) -> Vec<f64> {
    let mut values = vec![f64::NAN; tori.len()];
    for width in [2, 4, 8] {
        let members: Vec<usize> = (0..tori.len()).filter(|&index| tori[index].1 == width).collect();
        if members.is_empty() {
            continue;
        }
        let rows: Vec<usize> = members.iter().map(|&index| tori[index].0).collect();
        for (index, value) in members.iter().zip(per_width(width, &rows)) {
            values[*index] = value;
        }
    }
    values
}

/// For closed tiles of side 2 on rows of four sites: entry [y][middle * 16 + upper] is the set of
/// lower rows (bit = row) such that the tile with corner column y on the three consecutive rows
/// satisfies the table.
fn corner_masks(table: &[bool]) -> Vec<Vec<u16>> {
    (0..4)
        .map(|column| {
            (0..256usize)
                .map(|pair| {
                    (0..16usize)
                        .filter(|&lower| table[tile_from_rows(&[lower, pair / 16, pair % 16], column, 4)])
                        .map(|lower| 1u16 << lower)
                        .sum()
                })
                .collect()
        })
        .collect()
}

/// Where the ring of rows is cut open: at the corner row with the fewest tiles (the cheapest),
/// with the most tiles, or at a given row. The result does not depend on the choice.
#[derive(Clone, Copy)]
enum Cut {
    Fewest,
    Most,
    At(usize),
}

/// Sum of the weights of the configurations of the torus rows x 4 in which, for every listed tile
/// (corner (x, y), copy), the closed tile of side 2 at (x, y) satisfies `masks[copy]`.
/// The state of the transfer is a pair of consecutive rows. The tiles with corner row x involve the
/// rows x, x + 1, x + 2. The ring is cut by fixing the row cut + 1 and the part of the row `cut`
/// that the tiles with corner row `cut` see.
fn constrained_sum(
    rows: usize,
    weights: &RowWeights,
    masks: &[Vec<Vec<u16>>],
    tiles: &[(usize, usize, usize)],
    cut: Cut,
) -> f64 {
    let states = weights.states;
    let pairs = states * states;
    assert!(weights.width == 4 && rows >= 4);
    let mut allowed = vec![u16::MAX; rows * pairs];
    let mut count = vec![0usize; rows];
    let mut seen = vec![0usize; rows];
    for &(x, y, copy) in tiles {
        for (slot, mask) in allowed[x * pairs..(x + 1) * pairs].iter_mut().zip(&masks[copy][y]) {
            *slot &= *mask;
        }
        count[x] += 1;
        for j in 0..3 {
            seen[x] |= 1 << ((y + j) % 4);
        }
    }
    let cut = match cut {
        Cut::Fewest => (0..rows).min_by_key(|&x| count[x]).unwrap(),
        Cut::Most => (0..rows).max_by_key(|&x| count[x]).unwrap(),
        Cut::At(x) => x,
    };
    // Weight of one step: the bonds from the row `middle` to the row `upper`, and the row `upper`.
    let step: Vec<f64> = (0..pairs).map(|pair| weights.bond[pair] * weights.row[pair % states]).collect();
    let mut total = 0.0;
    // Index of the state (lower row, upper row): upper * states + lower.
    let mut vector = vec![0.0; pairs];
    let mut next = vec![0.0; pairs];
    for fixed in 0..states {
        for part in 0..states {
            if part & !seen[cut] != 0 {
                continue;
            }
            // Factor of the corner row `cut`: rows (cut, cut + 1, cut + 2) = (part, fixed, upper).
            let mut alive = false;
            for slot in vector.iter_mut() {
                *slot = 0.0;
            }
            for upper in 0..states {
                if (allowed[cut * pairs + fixed * states + upper] >> part) & 1 == 1 {
                    vector[upper * states + fixed] = step[fixed * states + upper];
                    alive = true;
                }
            }
            if !alive {
                continue;
            }
            // Factors of the corner rows cut + 1, ..., cut + rows - 2.
            for offset in 1..rows - 1 {
                let x = (cut + offset) % rows;
                let table = &allowed[x * pairs..(x + 1) * pairs];
                for middle in 0..states {
                    let slice = &vector[middle * states..(middle + 1) * states];
                    let full: f64 = slice.iter().sum();
                    for upper in 0..states {
                        let mask = table[middle * states + upper];
                        let sum: f64 = if mask == u16::MAX {
                            full
                        } else {
                            (0..states).filter(|&lower| (mask >> lower) & 1 == 1).map(|lower| slice[lower]).sum()
                        };
                        next[upper * states + middle] = sum * step[middle * states + upper];
                    }
                }
                std::mem::swap(&mut vector, &mut next);
            }
            // Factor of the corner row cut - 1: rows (cut - 1, cut, cut + 1) = (lower, middle, fixed).
            let x = (cut + rows - 1) % rows;
            for middle in 0..states {
                if middle & seen[cut] != part {
                    continue;
                }
                let mask = allowed[x * pairs + middle * states + fixed];
                for lower in 0..states {
                    if (mask >> lower) & 1 == 1 {
                        total += vector[middle * states + lower] * step[middle * states + fixed];
                    }
                }
            }
        }
    }
    total
}

/// One family of positions for (A3) on the torus rows x width, tiles of side 2: a greedy random
/// packing of half-open tiles [x, x + 2) x [y, y + 2), each position uniform among those still
/// disjoint from the earlier ones, until none is left; then k uniform between 1 and the size of
/// the packing, and the family is the first k positions.
fn draw_family(generator: &mut Generator, rows: usize, width: usize) -> Vec<(usize, usize)> {
    let mut covered = vec![false; rows * width];
    let mut packing = Vec::new();
    loop {
        let mut free = Vec::new();
        for x in 0..rows {
            for y in 0..width {
                if (0..2).all(|i| (0..2).all(|j| !covered[((x + i) % rows) * width + (y + j) % width])) {
                    free.push((x, y));
                }
            }
        }
        if free.is_empty() {
            break;
        }
        let (x, y) = free[generator.below(free.len())];
        for i in 0..2 {
            for j in 0..2 {
                covered[((x + i) % rows) * width + (y + j) % width] = true;
            }
        }
        packing.push((x, y));
    }
    let kept = 1 + generator.below(packing.len());
    packing.truncate(kept);
    packing
}

/// Whether two positions of the family lie in different alignment classes (x mod 2, y mod 2).
fn is_mixed(family: &[(usize, usize)]) -> bool {
    family.iter().any(|&(x, y)| (x % 2, y % 2) != (family[0].0 % 2, family[0].1 % 2))
}

/// A batch of families with at least the required number of mixed ones; redrawn otherwise.
fn draw_batch(generator: &mut Generator, rows: usize, width: usize, redraws: &mut usize) -> Vec<Vec<(usize, usize)>> {
    loop {
        let batch: Vec<Vec<(usize, usize)>> = (0..FAMILIES).map(|_| draw_family(generator, rows, width)).collect();
        if batch.iter().filter(|family| is_mixed(family)).count() >= MIXED_REQUIRED {
            return batch;
        }
        *redraws += 1;
    }
}

fn show_positions(family: &[(usize, usize)]) -> String {
    family.iter().map(|(x, y)| format!("({x},{y})")).collect::<Vec<_>>().join(" ")
}

/// Configuration of the closed tile with lower left corner (x, y) in a configuration of the torus
/// rows x width (site (x, y) is bit x width + y), read through a reflection of the local
/// coordinates. Used only by the enumerations.
#[allow(clippy::too_many_arguments)]
fn tile_of_torus(
    configuration: usize,
    rows: usize,
    width: usize,
    side: usize,
    x: usize,
    y: usize,
    flip_first: bool,
    flip_second: bool,
) -> usize {
    let edge = side + 1;
    let mut local = 0;
    for i in 0..edge {
        for j in 0..edge {
            let site_x = (x + if flip_first { side - i } else { i }) % rows;
            let site_y = (y + if flip_second { side - j } else { j }) % width;
            local |= ((configuration >> (site_x * width + site_y)) & 1) << (i + edge * j);
        }
    }
    local
}

/// Compensated (Neumaier) summation, used by the enumerations.
#[derive(Clone, Copy, Default)]
struct Accumulator {
    sum: f64,
    correction: f64,
}

impl Accumulator {
    fn add(&mut self, value: f64) {
        let total = self.sum + value;
        self.correction += if self.sum.abs() >= value.abs() { (self.sum - total) + value } else { (value - total) + self.sum };
        self.sum = total;
    }

    fn value(&self) -> f64 {
        self.sum + self.correction
    }
}

/// All configurations of a small torus with their weights for the four parameter sets, from the
/// definition: every site with its bond to (x + 1, y) and its bond to (x, y + 1).
struct Enumeration {
    rows: usize,
    width: usize,
    weights: Vec<[f64; 4]>,
}

impl Enumeration {
    fn new(rows: usize, width: usize) -> Self {
        let weights = (0..1usize << (rows * width))
            .map(|configuration| {
                let spin = |x: usize, y: usize| sign(configuration, (x % rows) * width + y % width);
                let (mut bonds, mut total) = (0, 0);
                for x in 0..rows {
                    for y in 0..width {
                        bonds += spin(x, y) * (spin(x + 1, y) + spin(x, y + 1));
                        total += spin(x, y);
                    }
                }
                let mut weight = [0.0; 4];
                for (slot, (coupling, field)) in weight.iter_mut().zip(PARAMETERS) {
                    *slot = (coupling * bonds as f64 + field * total as f64).exp();
                }
                weight
            })
            .collect();
        Enumeration { rows, width, weights }
    }

    /// Whether every tile of the aligned tiling satisfies its reflected copy (or the event itself).
    fn pattern_holds(&self, configuration: usize, side: usize, event: &[bool], reflected: bool) -> bool {
        (0..self.rows / side).all(|first| {
            (0..self.width / side).all(|second| {
                let flip_first = reflected && first % 2 == 1;
                let flip_second = reflected && second % 2 == 1;
                let (x, y) = (side * first, side * second);
                event[tile_of_torus(configuration, self.rows, self.width, side, x, y, flip_first, flip_second)]
            })
        })
    }

    /// Sum of the weights of the configurations that satisfy the condition, for each parameter set.
    fn sum(&self, keep: &dyn Fn(usize) -> bool) -> [f64; 4] {
        let mut total = [Accumulator::default(); 4];
        for (configuration, weight) in self.weights.iter().enumerate() {
            if keep(configuration) {
                for (slot, value) in total.iter_mut().zip(weight) {
                    slot.add(*value);
                }
            }
        }
        total.map(|accumulator| accumulator.value())
    }
}

/// Onsager's pressure by the midpoint rule on a grid x grid mesh of [0, 2 pi]^2 (the mesh is
/// symmetric under t -> 2 pi - t, so a quarter of it is summed), and by the same rule in one
/// angle after the other angle is integrated in closed form.
fn onsager(coupling: f64, grid: usize) -> (f64, f64) {
    let level = (2.0 * coupling).cosh().powi(2);
    let slope = (2.0 * coupling).sinh();
    let half = grid / 2;
    let cosines: Vec<f64> = (0..half).map(|index| (2.0 * PI * (index as f64 + 0.5) / grid as f64).cos()).collect();
    let (mut total, mut reduced) = (0.0, 0.0);
    for first in &cosines {
        let base = level - slope * first;
        let row: f64 = cosines.iter().map(|second| (base - slope * second).ln()).sum();
        total += row / half as f64;
        reduced += ((base + (base * base - slope * slope).sqrt()) / 2.0).ln();
    }
    let log_two = 2f64.ln();
    (log_two + 0.5 * total / half as f64, log_two + 0.5 * reduced / half as f64)
}

/// Logarithm of Kaufman's formula for the partition function at zero field of the torus with m
/// rows of n sites: Z = (1/2) (2 sinh 2K)^(mn/2) times the sum of the four products over l of
/// 2 cosh(m g_l / 2) or 2 sinh(m g_l / 2), l odd or l even, with cosh g_l = cosh 2K coth 2K - cos(pi l / n),
/// g_l > 0 except g_0 = 2K + log tanh K. It is used with |K|: every torus here has even sides, so
/// the sign of K does not change the sum.
fn kaufman_log(m: usize, n: usize, coupling: f64) -> f64 {
    let k = coupling.abs();
    let level = (2.0 * k).cosh() / (2.0 * k).tanh();
    let gamma = |index: usize| {
        if index % (2 * n) == 0 {
            2.0 * k + k.tanh().ln()
        } else {
            (level - (PI * index as f64 / n as f64).cos()).acosh()
        }
    };
    // Logarithm and sign of each of the four products.
    let mut terms = Vec::new();
    for parity in [1usize, 0] {
        for sine in [false, true] {
            let (mut log, mut sign) = (0.0, 1.0);
            for j in 1..=n {
                let argument = m as f64 / 2.0 * gamma(2 * j - parity);
                let tail = (-2.0 * argument.abs()).exp();
                log += argument.abs() + if sine { (-tail).ln_1p() } else { tail.ln_1p() };
                if sine && argument < 0.0 {
                    sign = -sign;
                }
            }
            terms.push((log, sign));
        }
    }
    let top = terms.iter().map(|term| term.0).fold(f64::NEG_INFINITY, f64::max);
    let sum: f64 = terms.iter().map(|&(log, sign)| sign * (log - top).exp()).sum();
    (m * n) as f64 / 2.0 * (2.0 * (2.0 * k).sinh()).ln() - 2f64.ln() + top + sum.ln()
}

/// Record of comparisons between two computations of the same number.
struct Check {
    comparisons: usize,
    failures: usize,
    largest: f64,
    place: String,
}

impl Check {
    fn new() -> Self {
        Check { comparisons: 0, failures: 0, largest: 0.0, place: String::from("none") }
    }

    fn compare(&mut self, left: f64, right: f64, place: &dyn Fn() -> String) {
        self.comparisons += 1;
        let difference = if left == right { 0.0 } else { (left - right).abs() / left.abs().max(right.abs()) };
        if !(difference <= TOLERANCE) {
            self.failures += 1;
        }
        if !(difference <= self.largest) && !self.largest.is_nan() {
            self.largest = difference;
            self.place = place();
        }
    }

    fn merge(&mut self, other: &Check) {
        self.comparisons += other.comparisons;
        self.failures += other.failures;
        if !(other.largest <= self.largest) && !self.largest.is_nan() {
            self.largest = other.largest;
            self.place = other.place.clone();
        }
    }

    fn passes(&self) -> bool {
        self.failures == 0
    }

    fn line(&self, title: &str) -> String {
        format!(
            "  {title}: {} comparisons, largest relative discrepancy {:.3e}{}",
            self.comparisons,
            self.largest,
            if self.passes() { String::new() } else { format!(" at {}; {} beyond 1e-10: FAIL", self.place, self.failures) }
        )
    }
}

/// Record of an inequality left <= right between logarithms over many cases.
struct Tally {
    cases: usize,
    violations: usize,
    /// Cases in which one side is the logarithm of zero, so that there is no finite margin.
    unbounded: usize,
    smallest: f64,
    place: String,
    /// Cases that hold with a negative margin inside the tolerance.
    negative: usize,
    /// Cases with a margin of absolute value at most 1e-12 (equalities up to rounding), and the
    /// smallest margin of the other cases.
    equal: usize,
    strict: f64,
    strict_place: String,
}

impl Tally {
    fn new() -> Self {
        Tally {
            cases: 0,
            violations: 0,
            unbounded: 0,
            smallest: f64::INFINITY,
            place: String::from("none"),
            negative: 0,
            equal: 0,
            strict: f64::INFINITY,
            strict_place: String::from("none"),
        }
    }

    /// Adds the case left <= right, where -infinity stands for the logarithm of zero, and returns
    /// whether it holds within the tolerance.
    fn add(&mut self, left: f64, right: f64, place: &dyn Fn() -> String) -> bool {
        self.cases += 1;
        if left == f64::NEG_INFINITY {
            self.unbounded += 1;
            return true;
        }
        if right == f64::NEG_INFINITY {
            self.unbounded += 1;
            self.violations += 1;
            return false;
        }
        let margin = right - left;
        if margin < self.smallest {
            self.smallest = margin;
            self.place = place();
        }
        if margin.abs() <= 1e-12 {
            self.equal += 1;
        } else if margin < self.strict {
            self.strict = margin;
            self.strict_place = place();
        }
        let holds = margin >= -TOLERANCE;
        if !holds {
            self.violations += 1;
        } else if margin < 0.0 {
            self.negative += 1;
        }
        holds
    }

    fn merge(&mut self, other: &Tally) {
        self.cases += other.cases;
        self.violations += other.violations;
        self.unbounded += other.unbounded;
        self.negative += other.negative;
        self.equal += other.equal;
        if other.smallest < self.smallest {
            self.smallest = other.smallest;
            self.place = other.place.clone();
        }
        if other.strict < self.strict {
            self.strict = other.strict;
            self.strict_place = other.strict_place.clone();
        }
    }

    fn smallest_text(&self) -> String {
        if self.smallest.is_finite() { format!("{:.6e}", self.smallest) } else { String::from("none") }
    }

    fn strict_text(&self) -> String {
        if self.strict.is_finite() { format!("{:.6e}", self.strict) } else { String::from("none") }
    }
}

/// The self-test: on the tori 4 x 4 (a = 2 and a = 1), 4 x 2 and 2 x 2 (a = 1), every Z_T and
/// Z_T(E) (reflected and translated copies) and, for a = 2 on 4 x 4, the probabilities of (A3) for
/// extra families, by enumeration of all configurations and by the transfer.
fn self_test(
    events_two: &[(&'static str, Vec<bool>)],
    events_one: &[(&'static str, Vec<bool>)],
    masks_two: &[Vec<Vec<Vec<u16>>>],
) -> Check {
    let mut total = Check::new();
    let mut generator = Generator::new(6);
    for (rows, width, side) in [(4usize, 4usize, 2usize), (4, 4, 1), (4, 2, 1), (2, 2, 1)] {
        let enumeration = Enumeration::new(rows, width);
        let events = if side == 2 { events_two } else { events_one };
        let configurations = 1usize << (rows * width);
        let brute_z = enumeration.sum(&|_| true);
        let brute_patterns: Vec<[[f64; 4]; 2]> = events
            .iter()
            .map(|(_, event)| {
                [
                    enumeration.sum(&|configuration| enumeration.pattern_holds(configuration, side, event, true)),
                    enumeration.sum(&|configuration| enumeration.pattern_holds(configuration, side, event, false)),
                ]
            })
            .collect();
        // For a = 2: the set of positions (bit x width + y) at which the translate of the event holds.
        let holds: Vec<Vec<u32>> = if side == 2 {
            events
                .iter()
                .map(|(_, event)| {
                    (0..configurations)
                        .map(|configuration| {
                            let mut set = 0u32;
                            for x in 0..rows {
                                for y in 0..width {
                                    if event[tile_of_torus(configuration, rows, width, 2, x, y, false, false)] {
                                        set |= 1 << (x * width + y);
                                    }
                                }
                            }
                            set
                        })
                        .collect()
                })
                .collect()
        } else {
            Vec::new()
        };
        let (mut partition, mut patterns, mut probabilities) = (Check::new(), Check::new(), Check::new());
        let mut family_count = 0;
        for (parameter, &(coupling, field)) in PARAMETERS.iter().enumerate() {
            let weights = RowWeights::new(width, coupling, field);
            let z = partition_sums(&weights, &[rows])[0];
            partition.compare(z, brute_z[parameter], &|| format!("Z_T, K = {coupling}, h = {field}, torus {rows} x {width}"));
            for (event_index, (name, event)) in events.iter().enumerate() {
                for (kind, reflected) in [(0usize, true), (1, false)] {
                    let value = pattern_sums(side, &weights, event, reflected, &[rows])[0];
                    patterns.compare(value, brute_patterns[event_index][kind][parameter], &|| {
                        format!("Z_T({name}), reflected {reflected}, K = {coupling}, h = {field}, torus {rows} x {width}, a = {side}")
                    });
                }
                if side != 2 {
                    continue;
                }
                for _ in 0..FAMILIES {
                    let family = draw_family(&mut generator, rows, width);
                    family_count += 1;
                    let set: u32 = family.iter().map(|&(x, y)| 1u32 << (x * width + y)).sum();
                    let mut brute = Accumulator::default();
                    for configuration in 0..configurations {
                        if holds[event_index][configuration] & set == set {
                            brute.add(enumeration.weights[configuration][parameter]);
                        }
                    }
                    let brute = brute.value();
                    let tiles: Vec<(usize, usize, usize)> = family.iter().map(|&(x, y)| (x, y, 0)).collect();
                    for cut in [Cut::Fewest, Cut::Most, Cut::At(0), Cut::At(1), Cut::At(2), Cut::At(3)] {
                        let value = constrained_sum(rows, &weights, &masks_two[event_index], &tiles, cut);
                        probabilities.compare(value / z, brute / brute_z[parameter], &|| {
                            format!("P for {name}, K = {coupling}, h = {field}, torus {rows} x {width}, positions {}", show_positions(&family))
                        });
                    }
                }
            }
        }
        println!("  torus {rows} x {width}, a = {side} ({configurations} configurations):");
        println!("  {}", partition.line("Z_T"));
        println!("  {}", patterns.line("Z_T(E), reflected and translated copies"));
        if side == 2 {
            println!(
                "  {}",
                probabilities.line(&format!("probabilities of (A3), {family_count} extra families, each with six choices of the cut"))
            );
        }
        for check in [&partition, &patterns, &probabilities] {
            total.merge(check);
        }
    }
    total
}

/// Additional check: the torus 6 x 4 by enumeration of its 16,777,216 configurations, row by row.
/// Returns, for every parameter set, the partition function; for every event of side 2 and family
/// the sums of the weights of the configurations in which the closed tile at every position of the
/// family satisfies the translate of the event (sums[event][family][parameter]); and for every
/// event of side 1 the sums over the configurations in which every tile of the aligned tiling
/// satisfies its reflected copy (kind 0) or the event itself (kind 1) (sums[event][kind][parameter]).
#[allow(clippy::type_complexity)]
fn six_by_four(
    events: &[(&'static str, Vec<bool>)],
    families: &[Vec<Vec<(usize, usize)>>],
    events_one: &[(&'static str, Vec<bool>)],
) -> (Vec<f64>, Vec<Vec<Vec<f64>>>, Vec<Vec<Vec<f64>>>) {
    let inner: Vec<i32> = (0..16).map(|word| (0..4).map(|y| sign(word, y) * sign(word, (y + 1) % 4)).sum()).collect();
    let spins: Vec<i32> = (0..16).map(|word| (0..4).map(|y| sign(word, y)).sum()).collect();
    let across: Vec<i32> = (0..256usize).map(|pair| (0..4).map(|y| sign(pair / 16, y) * sign(pair % 16, y)).sum()).collect();
    // For three consecutive rows (bits 0-3, 4-7, 8-11): the corner columns y at which the tile holds.
    let holds: Vec<Vec<u32>> = events
        .iter()
        .map(|(_, event)| {
            (0..4096usize)
                .map(|triple| {
                    (0..4).filter(|&y| event[tile_of_torus(triple, 4, 4, 2, 0, y, false, false)]).map(|y| 1u32 << y).sum()
                })
                .collect()
        })
        .collect();
    let sets: Vec<Vec<u32>> = families
        .iter()
        .map(|batch| batch.iter().map(|family| family.iter().map(|&(x, y)| 1u32 << (4 * x + y)).sum()).collect())
        .collect();
    // Side 1: for two consecutive rows (bits 0-3, 4-7), whether the four tiles of the slab hold;
    // slab[2 event + kind][parity of the slab].
    let slab: Vec<Vec<Vec<bool>>> = events_one
        .iter()
        .flat_map(|(_, event)| {
            [true, false].map(|reflected| {
                (0..2)
                    .map(|parity| {
                        (0..256usize)
                            .map(|pair| {
                                (0..4).all(|y| {
                                    event[tile_of_torus(pair, 2, 4, 1, 0, y, reflected && parity == 1, reflected && y % 2 == 1)]
                                })
                            })
                            .collect()
                    })
                    .collect()
            })
        })
        .collect();
    let per_event = families[0].len();
    // Class of a configuration: (sum over bonds of s s') + 48 and (sum of s) + 24.
    let classes = 97 * 49;
    let mut histogram = vec![0u64; classes];
    let mut counts = vec![0u32; events.len() * per_event * classes];
    let mut counts_one = vec![0u32; slab.len() * classes];
    let mut early = vec![0u32; events.len()];
    let mut early_one = vec![false; slab.len()];
    for prefix in 0..1usize << 20 {
        let r = [prefix & 15, (prefix >> 4) & 15, (prefix >> 8) & 15, (prefix >> 12) & 15, (prefix >> 16) & 15];
        let mut bonds = 0;
        let mut total = 0;
        for x in 0..5 {
            bonds += inner[r[x]];
            total += spins[r[x]];
        }
        for x in 0..4 {
            bonds += across[r[x] * 16 + r[x + 1]];
        }
        for (event, slot) in early.iter_mut().enumerate() {
            *slot = holds[event][r[0] | r[1] << 4 | r[2] << 8]
                | holds[event][r[1] | r[2] << 4 | r[3] << 8] << 4
                | holds[event][r[2] | r[3] << 4 | r[4] << 8] << 8;
        }
        for (index, slot) in early_one.iter_mut().enumerate() {
            let table = &slab[index];
            *slot = table[0][r[0] | r[1] << 4] && table[1][r[1] | r[2] << 4] && table[0][r[2] | r[3] << 4] && table[1][r[3] | r[4] << 4];
        }
        for last in 0..16 {
            let all = bonds + inner[last] + across[r[4] * 16 + last] + across[last * 16 + r[0]];
            let class = (all + 48) as usize * 49 + (total + spins[last] + 24) as usize;
            histogram[class] += 1;
            for (index, &open) in early_one.iter().enumerate() {
                if open && slab[index][0][r[4] | last << 4] && slab[index][1][last | r[0] << 4] {
                    counts_one[index * classes + class] += 1;
                }
            }
            for event in 0..events.len() {
                let positions = early[event]
                    | holds[event][r[3] | r[4] << 4 | last << 8] << 12
                    | holds[event][r[4] | last << 4 | r[0] << 8] << 16
                    | holds[event][last | r[0] << 4 | r[1] << 8] << 20;
                if positions == 0 {
                    continue;
                }
                for (family, set) in sets[event].iter().enumerate() {
                    if positions & set == *set {
                        counts[(event * per_event + family) * classes + class] += 1;
                    }
                }
            }
        }
    }
    let weight = |parameter: usize, class: usize| {
        let (coupling, field) = PARAMETERS[parameter];
        (coupling * (class / 49) as f64 - coupling * 48.0 + field * (class % 49) as f64 - field * 24.0).exp()
    };
    let partition: Vec<f64> = (0..4)
        .map(|parameter| (0..classes).filter(|&class| histogram[class] > 0).map(|class| histogram[class] as f64 * weight(parameter, class)).sum())
        .collect();
    let weighted = |slice: &[u32]| -> Vec<f64> {
        (0..4)
            .map(|parameter| (0..classes).filter(|&class| slice[class] > 0).map(|class| slice[class] as f64 * weight(parameter, class)).sum())
            .collect()
    };
    let sums = (0..events.len())
        .map(|event| {
            (0..per_event)
                .map(|family| weighted(&counts[(event * per_event + family) * classes..(event * per_event + family + 1) * classes]))
                .collect()
        })
        .collect();
    let sums_one = (0..events_one.len())
        .map(|event| (0..2).map(|kind| weighted(&counts_one[(2 * event + kind) * classes..(2 * event + kind + 1) * classes])).collect())
        .collect();
    (partition, sums, sums_one)
}

/// Deep check (option `--deep`, not part of the registered run): the configurations of the torus
/// rows x 4 in which every listed tile holds, enumerated row by row. A branch is left as soon as a
/// tile whose three rows are known fails; no transfer is used. The rows are assigned in the order
/// start, start + 1, ... around the ring, and `depth` counts them in that order.
struct Search {
    rows: usize,
    /// For the corner row at each depth: whether three consecutive rows (bits 0-3, 4-7, 8-11)
    /// satisfy all the tiles of that corner row; empty if it has no tile.
    pass_at: Vec<Vec<bool>>,
    inner: Vec<i32>,
    spins: Vec<i32>,
    across: Vec<i32>,
    row: [usize; 16],
    /// Number of configurations by class: ((sum over bonds of s s') + 8 rows, (sum of s) + 4 rows).
    histogram: Vec<u64>,
}

impl Search {
    fn descend(&mut self, depth: usize, bonds: i32, total: i32) {
        let last = depth + 1 == self.rows;
        let check = depth >= 2 && !self.pass_at[depth - 2].is_empty();
        let base = if depth >= 2 { self.row[depth - 2] | self.row[depth - 1] << 4 } else { 0 };
        for word in 0..16 {
            if check && !self.pass_at[depth - 2][base | word << 8] {
                continue;
            }
            let mut bonds_here = bonds + self.inner[word];
            if depth > 0 {
                bonds_here += self.across[self.row[depth - 1] * 16 + word];
            }
            let total_here = total + self.spins[word];
            self.row[depth] = word;
            if !last {
                self.descend(depth + 1, bonds_here, total_here);
                continue;
            }
            // The last two corner rows of the ring involve the first rows again.
            let before = self.row[depth - 1] | word << 4 | self.row[0] << 8;
            let here = word | self.row[0] << 4 | self.row[1] << 8;
            if (self.pass_at[depth - 1].is_empty() || self.pass_at[depth - 1][before])
                && (self.pass_at[depth].is_empty() || self.pass_at[depth][here])
            {
                let all = bonds_here + self.across[word * 16 + self.row[0]];
                let class = (all + 8 * self.rows as i32) as usize * (8 * self.rows + 1) + (total_here + 4 * self.rows as i32) as usize;
                self.histogram[class] += 1;
            }
        }
    }
}

/// Sums of the weights, for the four parameter sets, of the configurations of the torus rows x 4 in
/// which every listed tile (corner (x, y), copy) holds, and the number of these configurations, by
/// the search above. `holds[copy][three rows]` is the set of corner columns y at which that copy of
/// the event holds. The first row of the enumeration is chosen to make the search short; the set of
/// configurations that is enumerated does not depend on it.
fn restricted_sums(rows: usize, holds: &[Vec<u32>], tiles: &[(usize, usize, usize)]) -> ([f64; 4], u64) {
    let mut pass: Vec<Vec<bool>> = vec![Vec::new(); rows];
    for &(x, y, copy) in tiles {
        if pass[x].is_empty() {
            pass[x] = vec![true; 4096];
        }
        for (triple, slot) in pass[x].iter_mut().enumerate() {
            *slot = *slot && (holds[copy][triple] >> y) & 1 == 1;
        }
    }
    let share: Vec<f64> = pass
        .iter()
        .map(|table| if table.is_empty() { 1.0 } else { table.iter().filter(|&&allowed| allowed).count() as f64 / 4096.0 })
        .collect();
    // Estimated number of visits of the search that starts at a given row.
    let work = |start: usize| -> f64 {
        let (mut alive, mut visits) = (256.0, 272.0);
        for depth in 2..rows {
            visits += 16.0 * alive;
            alive *= 16.0 * share[(start + depth - 2) % rows];
        }
        visits
    };
    let start = (0..rows).min_by(|&a, &b| work(a).partial_cmp(&work(b)).unwrap()).unwrap();
    let mut search = Search {
        rows,
        pass_at: (0..rows).map(|depth| pass[(start + depth) % rows].clone()).collect(),
        inner: (0..16).map(|word| (0..4).map(|y| sign(word, y) * sign(word, (y + 1) % 4)).sum()).collect(),
        spins: (0..16).map(|word| (0..4).map(|y| sign(word, y)).sum()).collect(),
        across: (0..256usize).map(|pair| (0..4).map(|y| sign(pair / 16, y) * sign(pair % 16, y)).sum()).collect(),
        row: [0; 16],
        histogram: vec![0; (16 * rows + 1) * (8 * rows + 1)],
    };
    search.descend(0, 0, 0);
    let mut sums = [0.0; 4];
    for (slot, (coupling, field)) in sums.iter_mut().zip(PARAMETERS) {
        let mut total = Accumulator::default();
        for (class, &count) in search.histogram.iter().enumerate() {
            if count > 0 {
                let bonds = (class / (8 * rows + 1)) as f64 - (8 * rows) as f64;
                let spins = (class % (8 * rows + 1)) as f64 - (4 * rows) as f64;
                total.add(count as f64 * (coupling * bonds + field * spins).exp());
            }
        }
        *slot = total.value();
    }
    (sums, search.histogram.iter().sum())
}

/// The registered tori for tiles of side `side`; the first is T_0.
fn tori(side: usize) -> Vec<(usize, usize)> {
    if side == 2 {
        vec![(4, 4), (8, 4), (12, 4), (16, 4), (8, 8), (16, 8)]
    } else {
        vec![(2, 2), (4, 2), (4, 4), (8, 4), (8, 8)]
    }
}

/// Whether the second torus is the first with one side made longer.
fn grows(small: (usize, usize), large: (usize, usize)) -> bool {
    (small.0 == large.0 && small.1 < large.1)
        || (small.1 == large.1 && small.0 < large.0)
        || (small.0 == large.1 && small.1 < large.0)
        || (small.1 == large.0 && small.0 < large.1)
}

fn torus_name(torus: &(usize, usize)) -> String {
    format!("{} x {}", torus.0, torus.1)
}

fn main() {
    let start = Instant::now();
    let list_families = std::env::args().any(|argument| argument == "--list");
    let deep = std::env::args().any(|argument| argument == "--deep");
    let events_two = events(2);
    let events_one = events(1);

    println!("YM-GLUE8s part A: the chessboard step in two dimensions, Ising model, exact transfer");
    println!("Registration: docs/plans/yang-mills-mass-gap/ledger/evidence/YM-GLUE8s/REGISTRATION.md, part A");
    println!("Weight exp(K sum over bonds of s s' + h sum of s) on the torus n_1 x n_2 (a side of length 2 has two");
    println!("bonds between its two sites). Site (i, j) of a closed tile of side a is bit i + (a + 1) j of the tile");
    println!("configuration, bit 1 for spin +; i runs along the first direction, j along the second.");
    println!("Tile (I, J) of the aligned tiling has its corner at (a I, a J); its reflected copy reverses i for odd I");
    println!("and j for odd J; a translated copy is the event itself.");
    println!("Generator: SplitMix64, uniform numbers from the top 53 bits. Seeds 1, 2, 3 (E4, E5, E6), 4 (F3),");
    println!("5 (positions for (A3)). Seeds 6 and 7 are not registered: extra families of the self-test and of the");
    println!("additional check on the torus 6 x 4.");
    println!("Tolerance of every comparison: 1e-10 on the difference of logarithms.");
    println!();
    println!("READINGS OF THE REGISTRATION, where it leaves a choice");
    println!("  1. Relative tolerance 1e-10: x <= y holds if log x <= log y + 1e-10. Prediction 3 has no registered");
    println!("     tolerance; the same one is used.");
    println!("  2. (A1): for T = T_0 the two sides are the same number; T_0 is printed and is not counted as a case.");
    println!("  3. (A2): the pairs are all pairs of registered tori of the same a with one side equal and the other");
    println!("     longer; the comparison with p and the place of the smallest excess are made for each a.");
    println!("  4. (A3): the first inequality (P <= bound 1) is tested for every family. The second (bound 1 <= bound 2)");
    println!("     does not depend on the family and is tested for every torus and event with h = 0; P <= bound 2 is");
    println!("     also tested for every family with h = 0.");
    println!("  5. Families: see POSITIONS below. A batch with fewer than 10 mixed families would be drawn again.");
    println!("  6. Recorded only: translated copies replace the reflected ones in Z_T(E) and in Z_T0(E); the exponent k");
    println!("     replaces k/a^2 in both bounds.");
    println!("  7. The self-test also covers a = 1 (tori 4 x 4, 4 x 2, 2 x 2). No registered position lies on 4 x 4, so");
    println!("     it draws 40 extra families for each event and parameter set (seed 6).");
    println!("  8. An empty pattern (Z_T(E) = 0) or a family with P = 0 has no finite margin: such cases are counted");
    println!("     and left out of the smallest margins.");
    println!();
    println!("EVENTS (random tables in hexadecimal: digit n holds the configurations 4n, ..., 4n + 3, lowest bit first)");
    for (name, event) in events_two.iter().chain(events_one.iter()) {
        let size = event.iter().filter(|&&member| member).count();
        if ["E4", "E5", "E6", "F3"].contains(name) {
            println!("  {name}: {size} of {} configurations, table {}", event.len(), hexadecimal(event));
        } else {
            println!("  {name}: {size} of {} configurations", event.len());
        }
    }

    // For each event of side 2 and each of its four reflected copies: the tables of the pair-of-rows
    // transfer. Copy 0 is the event itself.
    let masks_two: Vec<Vec<Vec<Vec<u16>>>> = events_two
        .iter()
        .map(|(_, event)| (0..4).map(|copy| corner_masks(&reflected_copy(event, 2, copy & 1 == 1, copy & 2 == 2))).collect())
        .collect();

    println!();
    println!("SELF-TEST: enumeration of all configurations against the transfer");
    let selftest = self_test(&events_two, &events_one, &masks_two);
    if !selftest.passes() {
        println!(
            "SELFTEST: FAIL (largest relative discrepancy {:.3e} at {}; {} of {} comparisons beyond 1e-10)",
            selftest.largest, selftest.place, selftest.failures, selftest.comparisons
        );
        println!("Nothing else is reported.");
        println!("run time {:.1} s", start.elapsed().as_secs_f64());
        std::process::exit(1);
    }
    println!("  passed: {} comparisons, largest relative discrepancy {:.3e}", selftest.comparisons, selftest.largest);

    // The registered families: one generator, in the order parameter set, torus, event, family.
    let family_tori = [(8usize, 4usize), (12, 4), (16, 4)];
    let mut generator = Generator::new(5);
    let mut redraws = 0;
    let mut families: Vec<Vec<Vec<Vec<Vec<(usize, usize)>>>>> = Vec::new();
    for _ in PARAMETERS {
        let mut by_torus = Vec::new();
        for &(rows, width) in &family_tori {
            let mut by_event = Vec::new();
            for _ in &events_two {
                by_event.push(draw_batch(&mut generator, rows, width, &mut redraws));
            }
            by_torus.push(by_event);
        }
        families.push(by_torus);
    }
    let mut digest = 0xCBF2_9CE4_8422_2325u64;
    let (mut family_total, mut mixed_total, mut mixed_least, mut size_total) = (0usize, 0usize, usize::MAX, 0usize);
    for batch in families.iter().flatten().flatten() {
        let mixed = batch.iter().filter(|family| is_mixed(family)).count();
        mixed_total += mixed;
        mixed_least = mixed_least.min(mixed);
        for family in batch {
            family_total += 1;
            size_total += family.len();
            for &(x, y) in family {
                for byte in [x as u64, y as u64] {
                    digest = (digest ^ byte).wrapping_mul(0x0000_0100_0000_01B3);
                }
            }
            digest = (digest ^ 0xFF).wrapping_mul(0x0000_0100_0000_01B3);
        }
    }
    println!();
    println!("POSITIONS FOR (A3): seed 5; order of the draws: parameter set, torus (8 x 4, 12 x 4, 16 x 4), event, family.");
    println!("  A family: a greedy random packing of half-open tiles, each position uniform among those still disjoint");
    println!("  from the earlier ones; k uniform between 1 and the size of the packing; the first k positions.");
    println!(
        "  {family_total} families, {size_total} positions, {mixed_total} mixed families (at least {mixed_least} of {FAMILIES} in every batch; \
         {MIXED_REQUIRED} required; {redraws} batches redrawn), FNV-1a digest of the positions {digest:016x}"
    );

    // Tallies of the predictions and of the recorded comparisons.
    let mut first_claim = Tally::new(); // (A1), reflected copies
    let mut first_claim_translated = Tally::new(); // (A1), translated copies, recorded
    let mut monotone = Tally::new(); // (A2), a side grows
    let mut above_pressure = Tally::new(); // (A2), at least p
    let (mut lists_with_pressure, mut lowest_on_largest) = (0usize, 0usize);
    let mut bound_one = Tally::new(); // (A3), P <= bound 1
    let mut bound_two = Tally::new(); // (A3), P <= bound 2, h = 0
    let mut chain = Tally::new(); // (A3), bound 1 <= bound 2, per torus and event, h = 0
    let mut translated_one = Tally::new(); // recorded: P <= bound 1 with translated copies
    let mut translated_chain = Tally::new(); // recorded: bound 1 <= bound 2 with translated copies
    let mut exponent_one = Tally::new(); // recorded: P <= bound 1 with exponent k
    let mut exponent_single = Tally::new(); // the same, single-class families only
    let mut exponent_mixed = Tally::new(); // the same, mixed-class families only
    let mut exponent_two = Tally::new(); // recorded: P <= (z*)^k, h = 0
    let mut zero_probabilities = 0usize;
    let mut failures: Vec<String> = Vec::new();
    // Additional checks of the program.
    let mut pressure_check = Check::new();
    let mut limit_check = Check::new();
    let mut kaufman_check = Check::new();
    let mut trivial_check = Check::new();
    let mut transposition_check = Check::new();
    let mut square_check = Check::new();
    let mut aligned_check = Check::new();
    let mut cut_check = Check::new();
    let mut listing: Vec<String> = Vec::new();

    for (parameter, &(coupling, field)) in PARAMETERS.iter().enumerate() {
        let weights: Vec<RowWeights> = [2, 4, 8].iter().map(|&width| RowWeights::new(width, coupling, field)).collect();
        let by_width = |width: usize| &weights[width.trailing_zeros() as usize - 1];
        println!();
        println!("PARAMETERS K = {coupling}, h = {field}");
        let pressure = if field == 0.0 {
            let (grid, reduced) = onsager(coupling, ONSAGER_GRID);
            println!("  Onsager's p = {grid:.15} (midpoint rule, {ONSAGER_GRID} x {ONSAGER_GRID}); {reduced:.15} (one angle integrated in closed form)");
            pressure_check.compare(grid, reduced, &|| format!("K = {coupling}"));
            // Additional check: Kaufman's formula on the torus 256 x 256. Above the critical coupling
            // the two phases add log 2 to log Z; the other corrections are below 1e-18 per site.
            let ordered = coupling.abs() > 0.5 * (1.0 + 2f64.sqrt()).ln();
            let large = (kaufman_log(256, 256, coupling) - if ordered { 2f64.ln() } else { 0.0 }) / 65536.0;
            println!("  the same from Kaufman's formula on the torus 256 x 256: {large:.15}");
            limit_check.compare(grid, large, &|| format!("K = {coupling}"));
            Some(grid)
        } else {
            println!("  h is not zero: the comparisons with p are not made");
            None
        };

        for side in [2usize, 1] {
            let events = if side == 2 { &events_two } else { &events_one };
            let list = tori(side);
            // The torus 4 x 8 is added for an additional check and is not a case of any prediction.
            let mut extended = list.clone();
            extended.push((4, 8));
            let extra = list.len();
            let tiles_of = |torus: &(usize, usize)| (torus.0 * torus.1 / (side * side)) as f64;
            let sites_of = |torus: &(usize, usize)| (torus.0 * torus.1) as f64;
            println!();
            println!("  a = {side}, K = {coupling}, h = {field}; T_0 = {}", torus_name(&list[0]));

            let z = on_tori(&extended, |width, rows| partition_sums(by_width(width), rows));
            let log_z: Vec<f64> = z.iter().map(|value| value.ln()).collect();

            // Additional checks of Z_T: Kaufman's formula (h = 0) and the transposed torus.
            if field == 0.0 {
                for (index, torus) in extended.iter().enumerate() {
                    kaufman_check.compare(z[index], kaufman_log(torus.0, torus.1, coupling).exp(), &|| {
                        format!("K = {coupling}, torus {}", torus_name(torus))
                    });
                }
            }
            let long = list.iter().position(|&torus| torus == (8, 4)).unwrap();
            transposition_check.compare(z[extra], z[long], &|| format!("Z_T, K = {coupling}, h = {field}, 4 x 8 against 8 x 4"));
            // Additional check: the event of all configurations gives Z_T through the slab kernels.
            let everything = vec![true; 1usize << ((side + 1) * (side + 1))];
            let trivial = on_tori(&list, |width, rows| pattern_sums(side, by_width(width), &everything, true, rows));
            for (index, torus) in list.iter().enumerate() {
                trivial_check.compare(trivial[index], z[index], &|| {
                    format!("K = {coupling}, h = {field}, a = {side}, torus {}", torus_name(torus))
                });
            }

            // (A2).
            let per_site: Vec<f64> = (0..list.len()).map(|index| log_z[index] / sites_of(&list[index])).collect();
            println!("    torus      (1/|T|) log Z_T     minus p");
            for (index, torus) in list.iter().enumerate() {
                match pressure {
                    Some(p) => println!("    {:<9}  {:.12}      {:.6e}", torus_name(torus), per_site[index], per_site[index] - p),
                    None => println!("    {:<9}  {:.12}      not tested", torus_name(torus), per_site[index]),
                }
            }
            let mut local = Tally::new();
            for (from, small) in list.iter().enumerate() {
                for (to, large) in list.iter().enumerate() {
                    if !grows(*small, *large) {
                        continue;
                    }
                    let place = || format!("K = {coupling}, h = {field}, {} -> {}", torus_name(small), torus_name(large));
                    if !local.add(per_site[to], per_site[from], &place) {
                        failures.push(format!("(A2) not monotone: {}: {:.15} -> {:.15}", place(), per_site[from], per_site[to]));
                    }
                }
            }
            println!(
                "    (A2) monotone when a side grows: {} of {} pairs, smallest decrease {} ({})",
                local.cases - local.violations,
                local.cases,
                local.smallest_text(),
                local.place
            );
            monotone.merge(&local);
            if let Some(p) = pressure {
                let mut local = Tally::new();
                for (index, torus) in list.iter().enumerate() {
                    let place = || format!("K = {coupling}, torus {}", torus_name(torus));
                    if !local.add(p, per_site[index], &place) {
                        failures.push(format!("(A2) below p: {}: {:.15} against p = {:.15}", place(), per_site[index], p));
                    }
                }
                let largest = (0..list.len()).max_by_key(|&index| list[index].0 * list[index].1).unwrap();
                let lowest = (0..list.len()).min_by(|&a, &b| per_site[a].partial_cmp(&per_site[b]).unwrap()).unwrap();
                lists_with_pressure += 1;
                if lowest == largest {
                    lowest_on_largest += 1;
                } else {
                    failures.push(format!(
                        "(A2) smallest excess not on the largest torus: K = {coupling}, a = {side}: smallest on {}, largest torus {}",
                        torus_name(&list[lowest]),
                        torus_name(&list[largest])
                    ));
                }
                println!(
                    "    (A2) at least p: {} of {} tori, smallest excess {} on {}; the largest torus is {}",
                    local.cases - local.violations,
                    local.cases,
                    local.smallest_text(),
                    torus_name(&list[lowest]),
                    torus_name(&list[largest])
                );
                above_pressure.merge(&local);
            }

            // Z_T(E) for the reflected copies (kind 0) and the translated copies (kind 1).
            let mut pattern: Vec<[Vec<f64>; 2]> = Vec::new();
            for (name, event) in events.iter() {
                let mut kinds = [Vec::new(), Vec::new()];
                for (kind, reflected) in [(0usize, true), (1, false)] {
                    let values = on_tori(&extended, |width, rows| pattern_sums(side, by_width(width), event, reflected, rows));
                    // Additional check: the torus 4 x 8 with the event against 8 x 4 with its transpose.
                    let other = pattern_sums(side, by_width(4), &transposed(event, side), reflected, &[8])[0];
                    transposition_check.compare(values[extra], other, &|| {
                        format!("Z_T({name}), reflected {reflected}, K = {coupling}, h = {field}, a = {side}, 4 x 8 against 8 x 4")
                    });
                    // Additional check: on the square torus 8 x 8 the transposed event gives the same sum
                    // (made for the events that differ from their transpose).
                    let mirror = transposed(event, side);
                    if mirror != *event {
                        let square = list.iter().position(|&torus| torus == (8, 8)).unwrap();
                        let other = pattern_sums(side, by_width(8), &mirror, reflected, &[8])[0];
                        square_check.compare(values[square], other, &|| {
                            format!("Z_T({name}), reflected {reflected}, K = {coupling}, h = {field}, a = {side}, 8 x 8 against the transposed event")
                        });
                    }
                    kinds[kind] = values;
                }
                pattern.push(kinds);
            }

            // (A1) and its recorded variant.
            for (kind, title) in [(0usize, "(A1), reflected copies"), (1, "recorded only: (A1) with translated copies")] {
                println!("    {title}: event, torus, (1/#tiles) log Z_T(E), (1/4) log Z_T0(E), difference");
                let mut local = Tally::new();
                for (event_index, (name, _)) in events.iter().enumerate() {
                    let reference = pattern[event_index][kind][0].ln() / 4.0;
                    for (index, torus) in list.iter().enumerate() {
                        let value = pattern[event_index][kind][index].ln() / tiles_of(torus);
                        if index == 0 {
                            println!("      {name}  {:<7}  {:>17.12}  {:>17.12}  T_0", torus_name(torus), value, reference);
                            continue;
                        }
                        let place = || format!("K = {coupling}, h = {field}, a = {side}, {name}, torus {}", torus_name(torus));
                        let holds = local.add(value, reference, &place);
                        let note = if value == f64::NEG_INFINITY {
                            String::from("empty on T")
                        } else if reference == f64::NEG_INFINITY {
                            String::from("empty on T_0, not on T")
                        } else {
                            format!("{:.6e}", reference - value)
                        };
                        let flag = if holds { "" } else { "  VIOLATION" };
                        println!("      {name}  {:<7}  {:>17.12}  {:>17.12}  {note}{flag}", torus_name(torus), value, reference);
                        if !holds && kind == 0 {
                            failures.push(format!("(A1): {}: (1/#tiles) log Z_T(E) = {:.15}, (1/4) log Z_T0(E) = {:.15}", place(), value, reference));
                        }
                    }
                }
                println!(
                    "    {title}: holds in {} of {} cases, smallest difference {} ({}); {} equalities within 1e-12, \
                     smallest difference of the other cases {}; {} cases with an empty pattern",
                    local.cases - local.violations,
                    local.cases,
                    local.smallest_text(),
                    local.place,
                    local.equal,
                    local.strict_text(),
                    local.unbounded
                );
                if kind == 0 { first_claim.merge(&local) } else { first_claim_translated.merge(&local) }
            }

            if side != 2 {
                continue;
            }

            // Additional check: the pair-of-rows transfer against the slab kernels on aligned tilings.
            for (index, &(rows, width)) in list.iter().enumerate() {
                if width != 4 {
                    continue;
                }
                let nothing = constrained_sum(rows, by_width(4), &masks_two[0], &[], Cut::Fewest);
                aligned_check.compare(nothing, z[index], &|| format!("no tile, K = {coupling}, h = {field}, torus {rows} x {width}"));
                for (event_index, (name, _)) in events.iter().enumerate() {
                    for (kind, reflected) in [(0usize, true), (1, false)] {
                        let mut tiles = Vec::new();
                        for first in 0..rows / 2 {
                            for second in 0..2 {
                                let copy = if reflected { first % 2 + 2 * (second % 2) } else { 0 };
                                tiles.push((2 * first, 2 * second, copy));
                            }
                        }
                        let value = constrained_sum(rows, by_width(4), &masks_two[event_index], &tiles, Cut::Fewest);
                        aligned_check.compare(value, pattern[event_index][kind][index], &|| {
                            format!("{name}, reflected {reflected}, K = {coupling}, h = {field}, torus {rows} x {width}")
                        });
                    }
                }
            }

            // (A3) and its recorded variants.
            println!("    (A3): P = P_T(the translate of E holds in the closed tile at every position of the family);");
            println!("      bound 1 = (Z_T(E)/Z_T)^(k/(a^2 #tiles)), bound 2 = (z*)^(k/a^2), z* = Z_T0(E)^(1/4) exp(-p a^2);");
            println!("      margin = log(bound) - log(P), the smallest over the families with P > 0;");
            println!("      chain = log z* - (1/#tiles) log(Z_T(E)/Z_T), so that log(bound 2/bound 1) = (k/a^2) chain.");
            println!("      torus    event  families  mixed  k       P = 0  margin 1       margin 2       chain");
            let mut recorded: Vec<String> = Vec::new();
            for (slot, &(rows, width)) in family_tori.iter().enumerate() {
                let index = list.iter().position(|&torus| torus == (rows, width)).unwrap();
                let tiles = tiles_of(&list[index]);
                for (event_index, (name, _)) in events.iter().enumerate() {
                    let batch = &families[parameter][slot][event_index];
                    let per_tile = (pattern[event_index][0][index].ln() - log_z[index]) / tiles;
                    let per_tile_translated = (pattern[event_index][1][index].ln() - log_z[index]) / tiles;
                    let star = pressure.map(|p| 0.25 * pattern[event_index][0][0].ln() - 4.0 * p);
                    let star_translated = pressure.map(|p| 0.25 * pattern[event_index][1][0].ln() - 4.0 * p);
                    let (mut one, mut two) = (Tally::new(), Tally::new());
                    let (mut moved, mut power, mut power_single, mut power_two) = (Tally::new(), Tally::new(), Tally::new(), Tally::new());
                    let (mut zero, mut least, mut most) = (0usize, usize::MAX, 0usize);
                    for (number, family) in batch.iter().enumerate() {
                        let k = family.len() as f64;
                        least = least.min(family.len());
                        most = most.max(family.len());
                        let place = || {
                            format!(
                                "K = {coupling}, h = {field}, torus {rows} x {width}, {name}, family {number}, positions {}",
                                show_positions(family)
                            )
                        };
                        let tiles_here: Vec<(usize, usize, usize)> = family.iter().map(|&(x, y)| (x, y, 0)).collect();
                        let sum = constrained_sum(rows, by_width(4), &masks_two[event_index], &tiles_here, Cut::Fewest);
                        if number < 2 {
                            // Additional check: the same sum with the ring cut at the busiest corner row.
                            let other = constrained_sum(rows, by_width(4), &masks_two[event_index], &tiles_here, Cut::Most);
                            cut_check.compare(sum, other, &place);
                        }
                        let log_probability = sum.ln() - log_z[index];
                        if sum == 0.0 {
                            zero += 1;
                        }
                        let log_one = k / 4.0 * per_tile;
                        if !one.add(log_probability, log_one, &place) {
                            failures.push(format!("(A3), bound 1: {}: log P = {:.15}, log bound = {:.15}", place(), log_probability, log_one));
                        }
                        if let Some(star) = star {
                            if !two.add(log_probability, k / 4.0 * star, &place) {
                                failures.push(format!(
                                    "(A3), bound 2: {}: log P = {:.15}, log bound = {:.15}",
                                    place(),
                                    log_probability,
                                    k / 4.0 * star
                                ));
                            }
                            power_two.add(log_probability, k * star, &place);
                        }
                        moved.add(log_probability, k / 4.0 * per_tile_translated, &place);
                        power.add(log_probability, k * per_tile, &place);
                        if is_mixed(family) {
                            exponent_mixed.add(log_probability, k * per_tile, &place);
                        } else {
                            power_single.add(log_probability, k * per_tile, &place);
                        }
                        if list_families {
                            listing.push(format!(
                                "{coupling} {field} {rows}x{width} {name} {number} k={} log P = {:.12} log bound 1 = {:.12} log bound 2 = {} positions {}",
                                family.len(),
                                log_probability,
                                log_one,
                                star.map_or(String::from("not tested"), |star| format!("{:.12}", k / 4.0 * star)),
                                show_positions(family)
                            ));
                        }
                    }
                    let mixed = batch.iter().filter(|family| is_mixed(family)).count();
                    let (two_text, chain_text) = match star {
                        Some(star) => {
                            let place = || format!("K = {coupling}, torus {rows} x {width}, {name}");
                            if !chain.add(per_tile, star, &place) {
                                failures.push(format!(
                                    "(A3), bound 1 above bound 2: {}: (1/#tiles) log(Z_T(E)/Z_T) = {:.15}, log z* = {:.15}",
                                    place(),
                                    per_tile,
                                    star
                                ));
                            }
                            translated_chain.add(per_tile_translated, star_translated.unwrap(), &place);
                            (two.smallest_text(), format!("{:.6e}", star - per_tile))
                        }
                        None => (String::from("not tested"), String::from("not tested")),
                    };
                    println!(
                        "      {:<7}  {name}     {:<8}  {:<5}  {:<6}  {:<5}  {:<13}  {:<13}  {}",
                        torus_name(&(rows, width)),
                        batch.len(),
                        mixed,
                        format!("{least}..{most}"),
                        zero,
                        one.smallest_text(),
                        two_text,
                        chain_text
                    );
                    recorded.push(format!(
                        "      {:<7}  {name}     {:>2} of {} ({:>2} empty), {:<13}  {:>2} of {}, {:<13}  {:>2} of {:<2}  {}",
                        torus_name(&(rows, width)),
                        moved.violations,
                        moved.cases,
                        if per_tile_translated == f64::NEG_INFINITY { moved.violations } else { 0 },
                        moved.smallest_text(),
                        power.violations,
                        power.cases,
                        power.smallest_text(),
                        power_single.violations,
                        power_single.cases,
                        if star.is_some() { format!("{:>2} of {}, {}", power_two.violations, power_two.cases, power_two.smallest_text()) } else { String::from("not tested") }
                    ));
                    zero_probabilities += zero;
                    bound_one.merge(&one);
                    bound_two.merge(&two);
                    translated_one.merge(&moved);
                    exponent_one.merge(&power);
                    exponent_single.merge(&power_single);
                    exponent_two.merge(&power_two);
                }
            }
            println!("    recorded only, (A3): violations and smallest margin of P <= bound, for three other bounds:");
            println!("      translated = bound 1 with translated copies in Z_T(E) (empty: the translated pattern has no configuration);");
            println!("      exponent k = bound 1 with the exponent k/#tiles; single = the same on the single-class families;");
            println!("      (z*)^k = bound 2 with the exponent k.");
            println!("      torus    event  translated                              exponent k                single     (z*)^k");
            for line in &recorded {
                println!("{line}");
            }
        }
    }

    // Additional check on the torus 6 x 4, which is not a registered torus: enumeration against the
    // pair-of-rows transfer, for tiles at arbitrary positions.
    let mut six_check = Check::new();
    let mut generator = Generator::new(7);
    let six_families: Vec<Vec<Vec<(usize, usize)>>> =
        events_two.iter().map(|_| (0..8).map(|_| draw_family(&mut generator, 6, 4)).collect()).collect();
    let (six_partition, six_sums, six_patterns) = six_by_four(&events_two, &six_families, &events_one);
    for (parameter, &(coupling, field)) in PARAMETERS.iter().enumerate() {
        let weights = RowWeights::new(4, coupling, field);
        let z = partition_sums(&weights, &[6])[0];
        six_check.compare(z, six_partition[parameter], &|| format!("Z_T, K = {coupling}, h = {field}"));
        for (event_index, batch) in six_families.iter().enumerate() {
            for (number, family) in batch.iter().enumerate() {
                let tiles: Vec<(usize, usize, usize)> = family.iter().map(|&(x, y)| (x, y, 0)).collect();
                let value = constrained_sum(6, &weights, &masks_two[event_index], &tiles, Cut::Fewest);
                six_check.compare(value / z, six_sums[event_index][number][parameter] / six_partition[parameter], &|| {
                    format!("{}, K = {coupling}, h = {field}, positions {}", events_two[event_index].0, show_positions(family))
                });
            }
        }
        for (event_index, (name, event)) in events_one.iter().enumerate() {
            for (kind, reflected) in [(0usize, true), (1, false)] {
                let value = pattern_sums(1, &weights, event, reflected, &[6])[0];
                six_check.compare(value, six_patterns[event_index][kind][parameter], &|| {
                    format!("Z_T({name}), reflected {reflected}, K = {coupling}, h = {field}")
                });
            }
        }
    }

    // Deep check, only with the option --deep: on the registered torus 8 x 4, Z_T(E) for both kinds
    // of copies and the sums of (A3) for registered families, by enumeration without any transfer.
    let mut deep_check = Check::new();
    let mut deep_lines: Vec<String> = Vec::new();
    if deep {
        let weights: Vec<RowWeights> = PARAMETERS.iter().map(|&(coupling, field)| RowWeights::new(4, coupling, field)).collect();
        for (event_index, (name, event)) in events_two.iter().enumerate() {
            let holds: Vec<Vec<u32>> = (0..4)
                .map(|copy| {
                    (0..4096usize)
                        .map(|triple| {
                            (0..4)
                                .filter(|&y| event[tile_of_torus(triple, 4, 4, 2, 0, y, copy & 1 == 1, copy & 2 == 2)])
                                .map(|y| 1u32 << y)
                                .sum()
                        })
                        .collect()
                })
                .collect();
            for reflected in [true, false] {
                let mut tiles = Vec::new();
                for first in 0..4 {
                    for second in 0..2 {
                        tiles.push((2 * first, 2 * second, if reflected { first % 2 + 2 * (second % 2) } else { 0 }));
                    }
                }
                let (sums, count) = restricted_sums(8, &holds, &tiles);
                let mut local = Check::new();
                for (parameter, &(coupling, field)) in PARAMETERS.iter().enumerate() {
                    let value = pattern_sums(2, &weights[parameter], event, reflected, &[8])[0];
                    local.compare(value, sums[parameter], &|| format!("Z_T({name}), reflected {reflected}, K = {coupling}, h = {field}"));
                }
                deep_lines.push(format!(
                    "  {name}, aligned tiling, {} copies: {count} configurations, largest relative discrepancy {:.3e}",
                    if reflected { "reflected" } else { "translated" },
                    local.largest
                ));
                deep_check.merge(&local);
            }
            for drawn in 0..PARAMETERS.len() {
                let Some(family) = families[drawn][0][event_index].iter().find(|family| family.len() >= 4) else {
                    continue;
                };
                let tiles: Vec<(usize, usize, usize)> = family.iter().map(|&(x, y)| (x, y, 0)).collect();
                let (sums, count) = restricted_sums(8, &holds, &tiles);
                let mut local = Check::new();
                for (parameter, &(coupling, field)) in PARAMETERS.iter().enumerate() {
                    let value = constrained_sum(8, &weights[parameter], &masks_two[event_index], &tiles, Cut::Fewest);
                    local.compare(value, sums[parameter], &|| {
                        format!("{name}, K = {coupling}, h = {field}, positions {}", show_positions(family))
                    });
                }
                deep_lines.push(format!(
                    "  {name}, registered family of parameter set {}, positions {}: {count} configurations, largest relative discrepancy {:.3e}",
                    drawn + 1,
                    show_positions(family),
                    local.largest
                ));
                deep_check.merge(&local);
            }
        }
    }

    println!();
    println!("ADDITIONAL CHECKS OF THE PROGRAM (not registered)");
    println!("{}", pressure_check.line("Onsager's p, two-dimensional midpoint rule against the one-dimensional reduction"));
    println!("{}", limit_check.line("Onsager's p against Kaufman's formula on the torus 256 x 256 (less log 2 per torus for K = 0.6)"));
    println!("{}", kaufman_check.line("Z_T at h = 0 against Kaufman's formula, every torus and 4 x 8"));
    println!("{}", trivial_check.line("Z_T(all configurations) through the slab kernels against Z_T, every torus"));
    println!("{}", transposition_check.line("Z_T and Z_T(E) on 4 x 8 (rows of 8) against 8 x 4 (rows of 4) with the transposed event"));
    println!("{}", aligned_check.line("pair-of-rows transfer against slab kernels: Z_T and Z_T(E), both kinds of copies, tori n x 4"));
    println!("{}", cut_check.line("(A3) sums of two families per batch with the ring cut at another row"));
    println!("{}", square_check.line("Z_T(E) on 8 x 8 against the transposed event, for the events that differ from their transpose"));
    println!(
        "{}",
        six_check.line("torus 6 x 4, enumeration of 16,777,216 configurations: Z_T, 48 probabilities for a = 2, and Z_T(F) for a = 1, per parameter set")
    );
    if deep {
        println!("  option --deep: torus 8 x 4 by enumeration row by row (each sum for the four parameter sets):");
        for line in &deep_lines {
            println!("  {line}");
        }
        println!("{}", deep_check.line("torus 8 x 4, enumeration: Z_T(E) for both kinds of copies and registered families of (A3)"));
    }
    let additional =
        [&pressure_check, &limit_check, &kaufman_check, &trivial_check, &transposition_check, &square_check, &aligned_check, &cut_check, &six_check, &deep_check];
    let additional_pass = additional.iter().all(|check| check.passes());
    let additional_largest = additional.iter().map(|check| check.largest).fold(0.0, f64::max);

    if list_families {
        println!();
        println!("FAMILIES OF (A3): K h torus event family k, log P, log bound 1, log bound 2, positions");
        for line in &listing {
            println!("{line}");
        }
    }

    if !failures.is_empty() {
        println!();
        println!("VIOLATIONS OF THE PREDICTIONS ({})", failures.len());
        for line in failures.iter().take(200) {
            println!("  {line}");
        }
        if failures.len() > 200 {
            println!("  ... and {} more", failures.len() - 200);
        }
    }

    let verdict = |pass: bool| if pass { "PASS" } else { "FAIL" };
    let second_pass = first_claim.violations == 0;
    let third_pass = monotone.violations == 0 && above_pressure.violations == 0 && lowest_on_largest == lists_with_pressure;
    let fourth_pass = bound_one.violations == 0 && chain.violations == 0 && bound_two.violations == 0;
    println!();
    println!("SUMMARY");
    println!("SELFTEST: PASS (largest relative discrepancy {:.3e}, {} comparisons)", selftest.largest, selftest.comparisons);
    println!(
        "PREDICTION 2 (A1): {}, cases {}, violations {}, smallest margin {} ({}); {} cases are equalities within 1e-12 \
         ({} of them with a negative margin, inside the tolerance); smallest margin of the other cases {} ({}); \
         cases with an empty pattern (Z_T(E) = 0): {}",
        verdict(second_pass),
        first_claim.cases,
        first_claim.violations,
        first_claim.smallest_text(),
        first_claim.place,
        first_claim.equal,
        first_claim.negative,
        first_claim.strict_text(),
        first_claim.strict_place,
        first_claim.unbounded
    );
    println!(
        "PREDICTION 3 (A2): {}, monotone in {} of {} pairs (smallest decrease {}, {}); at least p on {} of {} tori (smallest excess {}, {}); \
         smallest excess on the largest torus in {} of {} lists",
        verdict(third_pass),
        monotone.cases - monotone.violations,
        monotone.cases,
        monotone.smallest_text(),
        monotone.place,
        above_pressure.cases - above_pressure.violations,
        above_pressure.cases,
        above_pressure.smallest_text(),
        above_pressure.place,
        lowest_on_largest,
        lists_with_pressure
    );
    println!(
        "PREDICTION 4 (A3): {}, cases {} (bound 1) and {} (bound 2, h = 0), violations {} and {}, smallest margin {} (bound 1; {}) and {} (bound 2; {}); \
         bound 1 <= bound 2 in {} of {} torus/event cases (smallest {}); mixed-class families {} of {} (at least {} of {} in every batch); P = 0 in {} families",
        verdict(fourth_pass),
        bound_one.cases,
        bound_two.cases,
        bound_one.violations,
        bound_two.violations,
        bound_one.smallest_text(),
        bound_one.place,
        bound_two.smallest_text(),
        bound_two.place,
        chain.cases - chain.violations,
        chain.cases,
        chain.smallest_text(),
        mixed_total,
        family_total,
        mixed_least,
        FAMILIES,
        zero_probabilities
    );
    println!(
        "RECORDED ONLY: translated copies: (A1) violations {} of {}; (A3) violations {} of {}. Exponent k instead of k/a^2: violations {} of {}.",
        first_claim_translated.violations,
        first_claim_translated.cases,
        translated_one.violations,
        translated_one.cases,
        exponent_one.violations,
        exponent_one.cases
    );
    println!(
        "  recorded details: translated (A1): {} cases with an empty pattern, smallest margin {} ({}); translated (A3): {} violations with an empty \
         pattern on T, smallest margin {}; bound 1 <= bound 2 with translated copies: violations {} of {}.",
        first_claim_translated.unbounded,
        first_claim_translated.smallest_text(),
        first_claim_translated.place,
        translated_one.unbounded - zero_probabilities,
        translated_one.smallest_text(),
        translated_chain.violations,
        translated_chain.cases
    );
    println!(
        "  recorded details: exponent k: smallest margin {} ({}); on single-class families violations {} of {} (smallest margin {}); \
         on mixed-class families violations {} of {} (smallest margin {}; {}); \
         P <= (z*)^k, h = 0: violations {} of {} (smallest margin {}).",
        exponent_one.smallest_text(),
        exponent_one.place,
        exponent_single.violations,
        exponent_single.cases,
        exponent_single.smallest_text(),
        exponent_mixed.violations,
        exponent_mixed.cases,
        exponent_mixed.smallest_text(),
        exponent_mixed.place,
        exponent_two.violations,
        exponent_two.cases,
        exponent_two.smallest_text()
    );
    println!(
        "ADDITIONAL CHECKS (not registered): {} (largest relative discrepancy {:.3e})",
        verdict(additional_pass),
        additional_largest
    );
    println!("run time {:.1} s", start.elapsed().as_secs_f64());
}
