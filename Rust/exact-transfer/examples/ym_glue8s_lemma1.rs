//! YM-GLUE8s control, part B: Lemma 1 of notes/YM-GLUE8s-static-domination-suffices.md, tested by
//! exact optimal transport on a ring of 7 sites with values {0, 1, 2}.
//! Standard library only. Registration: ledger/evidence/YM-GLUE8s/REGISTRATION.md, part B,
//! predictions 5 and 6.
//!
//! Outside the registration and recorded only: a second minimizing coupling (the same transport
//! problem with the two laws exchanged), and the ratio left/right of (B1) for blocks with eta_B = 0.
//!
//! Compile: rustc -O --edition 2021 -C target-cpu=native ym_glue8s_lemma1.rs -o lemma1
//! Run:     nice -n 19 timeout 300 ./lemma1 > output-lemma1.txt

use std::time::Instant;

const RING: usize = 7;
const VALUES: usize = 3;
const PINS: usize = VALUES * VALUES;
const NONE: usize = usize::MAX;

/// ASCII "YMGLUE8S". Every stream seed is drawn from a SplitMix64 generator started here.
const MASTER_SEED: u64 = 0x594D_474C_5545_3853;
const KEPT_SAMPLES: u64 = 300;
const CASES_PER_SAMPLE: usize = 4;
const COUPLINGS: [f64; 3] = [0.3, 0.8, 1.5];
const RATE_FRACTIONS: [f64; 3] = [0.25, 0.5, 0.9];
const STRONG_FACTOR: f64 = 8.0;
const THETA_LIMIT: f64 = 0.95;
/// Absolute tolerance of the registered inequalities.
const TOLERANCE: f64 = 1e-7;
/// Requirements on every transport solution.
const GAP_LIMIT: f64 = 1e-9;
const MARGINAL_LIMIT: f64 = 1e-12;
/// Reporting thresholds only; they decide nothing.
const NEAR_MARGIN: f64 = 0.05;
const NONTRIVIAL: f64 = 1e-6;
const ALARM: f64 = 0.1;
/// Stop drawing samples for one part and coupling after this many draws, and say so.
const ATTEMPT_LIMIT: u64 = 20_000_000;
const FAILURE_REPORTS: usize = 3;

/// Couplings that are tested. The registration names the first two. The third is the minimizing
/// coupling that the solver returns when the two laws are exchanged; it is recorded only.
const MINIMIZING: usize = 0;
const INDEPENDENT: usize = 1;
const EXCHANGED: usize = 2;
const COUPLING_KINDS: usize = 3;
/// Two minimizing couplings count as different if some rho differs by more than this.
const DIFFERENT: f64 = 1e-9;

struct Part {
    number: usize,
    blocks: &'static str,
    /// b: sites in a block.
    block: usize,
    /// n_*: diameter of a block with its two pin sites.
    reach: usize,
    /// cbar: bound of the greedy choice of good pins.
    bound: f64,
    /// k for the four cases of a sample.
    lengths: [usize; CASES_PER_SAMPLE],
}

const PARTS: [Part; 2] = [
    Part { number: 1, blocks: "single sites", block: 1, reach: 2, bound: 0.2, lengths: [1, 2, 3, 4] },
    Part {
        number: 2,
        blocks: "pairs of adjacent sites",
        block: 2,
        reach: 3,
        bound: 0.15,
        lengths: [2, 3, 4, 4],
    },
];

// ---------------------------------------------------------------------------------------------
// Pseudo-random numbers.

struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        SplitMix64 { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut word = self.state;
        word = (word ^ (word >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        word = (word ^ (word >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        word ^ (word >> 31)
    }

    /// Uniform in [0, 1), 53 random bits.
    fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Uniform in 0..bound, by rejection.
    fn below(&mut self, bound: usize) -> usize {
        let bound = bound as u64;
        let limit = u64::MAX - u64::MAX % bound;
        loop {
            let draw = self.next_u64();
            if draw < limit {
                return (draw % bound) as usize;
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Configurations and the Hamming cost.

/// Value at `position` of a configuration written in base 3, position 0 first.
fn digit(configuration: usize, position: usize) -> usize {
    configuration / VALUES.pow(position as u32) % VALUES
}

/// Cost matrix of the Hamming distance on {0,1,2}^sites, row-major.
fn hamming_matrix(sites: usize) -> Vec<i64> {
    let states = VALUES.pow(sites as u32);
    let mut cost = vec![0i64; states * states];
    for left in 0..states {
        for right in 0..states {
            cost[left * states + right] =
                (0..sites).filter(|&position| digit(left, position) != digit(right, position)).count()
                    as i64;
        }
    }
    cost
}

fn cyclic_distance(first: usize, second: usize) -> usize {
    let difference = if first > second { first - second } else { second - first };
    difference.min(RING - difference)
}

fn total_variation(first: &[f64], second: &[f64]) -> f64 {
    0.5 * first.iter().zip(second).map(|(a, b)| (a - b).abs()).sum::<f64>()
}

// ---------------------------------------------------------------------------------------------
// Exact transport.

struct Plan {
    /// Row-major, rows = supply, columns = demand.
    flow: Vec<f64>,
    row_dual: Vec<i64>,
    column_dual: Vec<i64>,
    augmentations: u64,
    dual_updates: u64,
}

/// Transportation problem with integer costs >= 0 and real supplies and demands, by the
/// primal-dual (Hungarian) method. The duals stay integers with u_i + v_j <= cost_ij, starting
/// from 0. Flow is sent only through cells with u_i + v_j = cost_ij, along a path found by a
/// breadth-first search from the rows that still have supply to a column that still has demand.
/// If the search finds none, the duals of the reached rows are raised and those of the reached
/// columns lowered by the smallest slack, which opens at least one more column. An augmentation
/// takes the largest amount the path allows, so a supply, a demand or a flow becomes exactly 0;
/// flows never become negative. The method has no degenerate steps and needs no anti-cycling rule.
/// At the end the flow and the duals satisfy complementary slackness. `certify` checks the result
/// without reference to this function.
fn solve_transport(supply: &[f64], demand: &[f64], cost: &[i64]) -> Plan {
    let rows = supply.len();
    let columns = demand.len();
    assert_eq!(cost.len(), rows * columns);
    assert!(cost.iter().all(|&entry| entry >= 0));
    let mut flow = vec![0.0f64; rows * columns];
    let mut row_dual = vec![0i64; rows];
    let mut column_dual = vec![0i64; columns];
    let mut excess = supply.to_vec();
    let mut deficit = demand.to_vec();
    let mut row_reached = vec![false; rows];
    let mut column_reached = vec![false; columns];
    // Column through which a row was reached against a positive flow; NONE for a source row.
    let mut row_parent = vec![NONE; rows];
    // Row from which a column was reached through a tight cell.
    let mut column_parent = vec![NONE; columns];
    // Smallest slack cost - u - v from a reached row to each column that is not reached.
    let mut slack = vec![i64::MAX; columns];
    let mut slack_row = vec![NONE; columns];
    let mut queue: Vec<usize> = Vec::with_capacity(rows);
    let mut augmentations = 0u64;
    let mut dual_updates = 0u64;

    loop {
        // The two totals agree only up to rounding, so stop when either side is used up.
        if !excess.iter().any(|&value| value > 0.0) || !deficit.iter().any(|&value| value > 0.0) {
            break;
        }
        row_reached.fill(false);
        column_reached.fill(false);
        row_parent.fill(NONE);
        column_parent.fill(NONE);
        slack.fill(i64::MAX);
        slack_row.fill(NONE);
        queue.clear();
        for row in 0..rows {
            if excess[row] > 0.0 {
                row_reached[row] = true;
                queue.push(row);
            }
        }
        let mut head = 0;
        let target = 'search: loop {
            while head < queue.len() {
                let row = queue[head];
                head += 1;
                for column in 0..columns {
                    if column_reached[column] {
                        continue;
                    }
                    let reduced = cost[row * columns + column] - row_dual[row] - column_dual[column];
                    if reduced < slack[column] {
                        slack[column] = reduced;
                        slack_row[column] = row;
                    }
                    if reduced == 0 {
                        column_reached[column] = true;
                        column_parent[column] = row;
                        if deficit[column] > 0.0 {
                            break 'search column;
                        }
                        for other in 0..rows {
                            if !row_reached[other] && flow[other * columns + column] > 0.0 {
                                row_reached[other] = true;
                                row_parent[other] = column;
                                queue.push(other);
                            }
                        }
                    }
                }
            }
            // No path: change the duals. Every reached row has been scanned, so `slack` is current.
            let delta = (0..columns)
                .filter(|&column| !column_reached[column])
                .map(|column| slack[column])
                .min()
                .expect("a column with demand is not reached");
            assert!(delta > 0 && delta < i64::MAX);
            dual_updates += 1;
            for row in 0..rows {
                if row_reached[row] {
                    row_dual[row] += delta;
                }
            }
            for column in 0..columns {
                if column_reached[column] {
                    column_dual[column] -= delta;
                } else {
                    slack[column] -= delta;
                }
            }
            let mut found = NONE;
            for column in 0..columns {
                if !column_reached[column] && slack[column] == 0 {
                    column_reached[column] = true;
                    column_parent[column] = slack_row[column];
                    if deficit[column] > 0.0 {
                        found = column;
                        break;
                    }
                    for other in 0..rows {
                        if !row_reached[other] && flow[other * columns + column] > 0.0 {
                            row_reached[other] = true;
                            row_parent[other] = column;
                            queue.push(other);
                        }
                    }
                }
            }
            if found != NONE {
                break 'search found;
            }
        };

        // Largest amount the path target <- row <- column <- ... <- source row allows.
        let mut amount = deficit[target];
        let mut column = target;
        loop {
            let row = column_parent[column];
            let back = row_parent[row];
            if back == NONE {
                amount = amount.min(excess[row]);
                break;
            }
            amount = amount.min(flow[row * columns + back]);
            column = back;
        }
        deficit[target] -= amount;
        let mut column = target;
        loop {
            let row = column_parent[column];
            flow[row * columns + column] += amount;
            let back = row_parent[row];
            if back == NONE {
                excess[row] -= amount;
                break;
            }
            flow[row * columns + back] -= amount;
            column = back;
        }
        augmentations += 1;
    }
    Plan { flow, row_dual, column_dual, augmentations, dual_updates }
}

struct Certificate {
    primal: f64,
    dual: f64,
    /// Largest u_i + v_j - cost_ij; dual feasible if <= 0 (integers, so the test is exact).
    dual_excess: i64,
    marginal_error: f64,
    least_flow: f64,
}

/// Checks a plan from its flow and duals alone. By weak duality every coupling of the two laws
/// costs at least `dual` (up to the marginal error), so a small gap proves optimality.
fn certify(supply: &[f64], demand: &[f64], cost: &[i64], plan: &Plan) -> Certificate {
    let rows = supply.len();
    let columns = demand.len();
    let mut primal = 0.0;
    let mut dual_excess = i64::MIN;
    let mut marginal_error = 0.0f64;
    let mut least_flow = f64::INFINITY;
    let mut column_sums = vec![0.0f64; columns];
    for row in 0..rows {
        let mut row_sum = 0.0;
        for column in 0..columns {
            let cell = row * columns + column;
            let value = plan.flow[cell];
            row_sum += value;
            column_sums[column] += value;
            primal += value * cost[cell] as f64;
            least_flow = least_flow.min(value);
            dual_excess = dual_excess.max(plan.row_dual[row] + plan.column_dual[column] - cost[cell]);
        }
        marginal_error = marginal_error.max((row_sum - supply[row]).abs());
    }
    for column in 0..columns {
        marginal_error = marginal_error.max((column_sums[column] - demand[column]).abs());
    }
    let dual = (0..rows).map(|row| plan.row_dual[row] as f64 * supply[row]).sum::<f64>()
        + (0..columns).map(|column| plan.column_dual[column] as f64 * demand[column]).sum::<f64>();
    Certificate { primal, dual, dual_excess, marginal_error, least_flow }
}

struct SolverRecord {
    solves: u64,
    failures: u64,
    largest_gap: f64,
    largest_marginal_error: f64,
    largest_dual_excess: i64,
    least_flow: f64,
    most_augmentations: u64,
    most_dual_updates: u64,
    tv_checks: u64,
    largest_tv_error: f64,
    /// |sum over Lambda of rho - transport cost|: the two are equal for the Hamming cost.
    largest_sum_error: f64,
    /// Smallest rho(x) - TV(site marginals at x): never negative for a coupling.
    least_site_slack: f64,
    /// Largest |cost(p,q) - cost(q,p)| over the cases.
    largest_exchange_error: f64,
}

impl SolverRecord {
    fn new() -> Self {
        SolverRecord {
            solves: 0,
            failures: 0,
            largest_gap: 0.0,
            largest_marginal_error: 0.0,
            largest_dual_excess: i64::MIN,
            least_flow: f64::INFINITY,
            most_augmentations: 0,
            most_dual_updates: 0,
            tv_checks: 0,
            largest_tv_error: 0.0,
            largest_sum_error: 0.0,
            least_site_slack: f64::INFINITY,
            largest_exchange_error: 0.0,
        }
    }

    fn check_tv(&mut self, cost: f64, first: &[f64], second: &[f64]) {
        self.tv_checks += 1;
        self.largest_tv_error = self.largest_tv_error.max((cost - total_variation(first, second)).abs());
    }
}

/// Solves, certifies and records. Returns the plan and its cost.
fn checked_transport(
    supply: &[f64],
    demand: &[f64],
    cost: &[i64],
    record: &mut SolverRecord,
) -> (Plan, f64) {
    let plan = solve_transport(supply, demand, cost);
    let certificate = certify(supply, demand, cost, &plan);
    let gap = (certificate.primal - certificate.dual).abs();
    record.solves += 1;
    record.largest_gap = record.largest_gap.max(gap);
    record.largest_marginal_error = record.largest_marginal_error.max(certificate.marginal_error);
    record.largest_dual_excess = record.largest_dual_excess.max(certificate.dual_excess);
    record.least_flow = record.least_flow.min(certificate.least_flow);
    record.most_augmentations = record.most_augmentations.max(plan.augmentations);
    record.most_dual_updates = record.most_dual_updates.max(plan.dual_updates);
    let sound = certificate.dual_excess <= 0
        && gap < GAP_LIMIT
        && certificate.marginal_error <= MARGINAL_LIMIT
        && certificate.least_flow >= 0.0;
    if !sound {
        record.failures += 1;
    }
    (plan, certificate.primal)
}

/// Smallest cost over the vertices of the transportation polytope: every set of rows + columns - 1
/// cells that is a spanning tree gives one candidate, computed by removing leaves. For the
/// self-test of the solver; at most 20 cells.
fn brute_force_minimum(supply: &[f64], demand: &[f64], cost: &[i64]) -> f64 {
    let rows = supply.len();
    let columns = demand.len();
    let cells = rows * columns;
    assert!(cells <= 20);
    let row_mask: Vec<u32> = (0..rows)
        .map(|row| (0..columns).fold(0u32, |mask, column| mask | 1 << (row * columns + column)))
        .collect();
    let column_mask: Vec<u32> = (0..columns)
        .map(|column| (0..rows).fold(0u32, |mask, row| mask | 1 << (row * columns + column)))
        .collect();
    let mut best = f64::INFINITY;
    for basis in 0u32..1 << cells {
        if basis.count_ones() as usize != rows + columns - 1 {
            continue;
        }
        let mut remaining = basis;
        let mut rest_supply = supply.to_vec();
        let mut rest_demand = demand.to_vec();
        let mut total = 0.0;
        let mut feasible = true;
        while remaining != 0 && feasible {
            let mut leaf = None;
            for row in 0..rows {
                let incident = remaining & row_mask[row];
                if incident.count_ones() == 1 {
                    let cell = incident.trailing_zeros() as usize;
                    let amount = rest_supply[row];
                    rest_supply[row] = 0.0;
                    rest_demand[cell % columns] -= amount;
                    leaf = Some((cell, amount));
                    break;
                }
            }
            if leaf.is_none() {
                for column in 0..columns {
                    let incident = remaining & column_mask[column];
                    if incident.count_ones() == 1 {
                        let cell = incident.trailing_zeros() as usize;
                        let amount = rest_demand[column];
                        rest_demand[column] = 0.0;
                        rest_supply[cell / columns] -= amount;
                        leaf = Some((cell, amount));
                        break;
                    }
                }
            }
            match leaf {
                // No leaf: the cells contain a cycle and are not a spanning tree.
                None => feasible = false,
                Some((cell, amount)) => {
                    remaining &= !(1u32 << cell);
                    if amount < -1e-12 {
                        feasible = false;
                    }
                    total += amount.max(0.0) * cost[cell] as f64;
                }
            }
        }
        if feasible && total < best {
            best = total;
        }
    }
    best
}

// ---------------------------------------------------------------------------------------------
// The model.

struct Model {
    phi: [f64; VALUES],
    psi: [[f64; VALUES]; VALUES],
}

/// Unordered pairs of values, in the order in which psi is drawn.
const VALUE_PAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];

/// phi uniform in [.5, 1.5); psi = exp(g u), u symmetric with entries uniform in [-1, 1); with
/// probability 1/2 one unordered pair of values (uniform among the six, equal values included)
/// has psi multiplied by 8.
fn draw_model(generator: &mut SplitMix64, coupling: f64) -> (Model, Option<(usize, usize)>) {
    let mut phi = [0.0; VALUES];
    for entry in phi.iter_mut() {
        *entry = 0.5 + generator.uniform();
    }
    let mut psi = [[0.0; VALUES]; VALUES];
    for &(first, second) in &VALUE_PAIRS {
        let weight = (coupling * (2.0 * generator.uniform() - 1.0)).exp();
        psi[first][second] = weight;
        psi[second][first] = weight;
    }
    let strong = if generator.uniform() < 0.5 {
        Some(VALUE_PAIRS[generator.below(VALUE_PAIRS.len())])
    } else {
        None
    };
    if let Some((first, second)) = strong {
        psi[first][second] *= STRONG_FACTOR;
        if first != second {
            psi[second][first] *= STRONG_FACTOR;
        }
    }
    (Model { phi, psi }, strong)
}

/// Conditional law of an arc of `sites` consecutive sites given the values `left` and `right` of
/// its two neighbors: proportional to the phi of the arc and all psi that touch it. Configuration
/// index = sum over positions of value * 3^position, position 0 at the left end.
/// For one site the weight is (psi[left][a] * psi[a][right]) * phi[a], which is the same number
/// when left and right are exchanged, because psi is stored symmetric.
fn arc_law(model: &Model, sites: usize, left: usize, right: usize) -> Vec<f64> {
    let states = VALUES.pow(sites as u32);
    let mut law = Vec::with_capacity(states);
    let mut total = 0.0;
    for configuration in 0..states {
        let mut bonds = model.psi[left][digit(configuration, 0)];
        for position in 0..sites - 1 {
            bonds *= model.psi[digit(configuration, position)][digit(configuration, position + 1)];
        }
        bonds *= model.psi[digit(configuration, sites - 1)][right];
        let mut fields = 1.0;
        for position in 0..sites {
            fields *= model.phi[digit(configuration, position)];
        }
        let weight = bonds * fields;
        total += weight;
        law.push(weight);
    }
    for entry in law.iter_mut() {
        *entry /= total;
    }
    law
}

// ---------------------------------------------------------------------------------------------
// Good pins.

struct GoodSet {
    /// Indexed by 3 * (left value) + (right value).
    good: [bool; PINS],
    size: usize,
    /// c: largest cost / (number of pin sites that differ) over pairs of good pins.
    constant: f64,
    /// theta = 2 c.
    theta: f64,
}

fn pin_differences(first: usize, second: usize) -> usize {
    (first / VALUES != second / VALUES) as usize + (first % VALUES != second % VALUES) as usize
}

fn draw_order(generator: &mut SplitMix64) -> [usize; PINS] {
    let mut order = [0; PINS];
    for (index, entry) in order.iter_mut().enumerate() {
        *entry = index;
    }
    for last in (1..PINS).rev() {
        order.swap(last, generator.below(last + 1));
    }
    order
}

/// Greedy good set: a pin is kept if, for every pin kept before it, the transport cost between the
/// two block laws divided by the number of pin sites where they differ is at most cbar. The costs
/// that the rule does not need (after the first violation) are not computed.
fn build_good_set(
    model: &Model,
    part: &Part,
    order: &[usize; PINS],
    hamming: &[i64],
    record: &mut SolverRecord,
) -> GoodSet {
    let laws: Vec<Vec<f64>> =
        (0..PINS).map(|pin| arc_law(model, part.block, pin / VALUES, pin % VALUES)).collect();
    let mut kept: Vec<usize> = Vec::new();
    let mut constant = 0.0f64;
    for &pin in order {
        let mut largest = 0.0f64;
        let mut accept = true;
        for &other in &kept {
            let (_, cost) = checked_transport(&laws[pin], &laws[other], hamming, record);
            if part.block == 1 {
                record.check_tv(cost, &laws[pin], &laws[other]);
            }
            let ratio = cost / pin_differences(pin, other) as f64;
            if !(ratio <= part.bound) {
                accept = false;
                break;
            }
            largest = largest.max(ratio);
        }
        if accept {
            kept.push(pin);
            constant = constant.max(largest);
        }
    }
    let mut good = [false; PINS];
    for &pin in &kept {
        good[pin] = true;
    }
    GoodSet { good, size: kept.len(), constant, theta: 2.0 * constant }
}

// ---------------------------------------------------------------------------------------------
// Samples and cases.

struct Sample {
    attempt: u64,
    /// State of the generator of the stream before the sample was drawn.
    state_before: u64,
    model: Model,
    strong: Option<(usize, usize)>,
    order: [usize; PINS],
    good: GoodSet,
}

struct Case {
    start: usize,
    length: usize,
    /// s and s'. Entries at the sites of Lambda are 0 and are not used.
    first: [usize; RING],
    second: [usize; RING],
}

fn draw_case(generator: &mut SplitMix64, length: usize) -> Case {
    let start = generator.below(RING);
    let inside = |site: usize| (site + RING - start) % RING < length;
    loop {
        let mut first = [0; RING];
        let mut second = [0; RING];
        for site in 0..RING {
            if !inside(site) {
                first[site] = generator.below(VALUES);
            }
        }
        for site in 0..RING {
            if !inside(site) {
                second[site] = generator.below(VALUES);
            }
        }
        if first != second {
            return Case { start, length, first, second };
        }
    }
}

/// One inequality (B1). `left` and `right` are indexed by the coupling.
struct BlockReport {
    sites: Vec<usize>,
    pins: [usize; 2],
    /// beta_B(s) and beta_B(s').
    beta: [f64; 2],
    eta: f64,
    left: [f64; COUPLING_KINDS],
    right: [f64; COUPLING_KINDS],
}

/// One inequality (B2). The right side does not depend on the coupling.
struct RateReport {
    site: usize,
    fraction: f64,
    rate: f64,
    factor: f64,
    left: [f64; COUPLING_KINDS],
    right: f64,
}

struct CaseReport {
    cost: f64,
    /// s = s' on both neighbors of Lambda, so the two laws are equal.
    neighbors_equal: bool,
    rho: [[f64; RING]; COUPLING_KINDS],
    blocks: Vec<BlockReport>,
    rates: Vec<RateReport>,
}

/// Probability under `law` on Lambda that the pin values of a block are not good. A pin site of
/// Lambda takes the random value, a pin site off Lambda the value of `outside`.
fn bad_pin_probability(
    law: &[f64],
    outside: &[usize; RING],
    position_of: &[usize; RING],
    pins: [usize; 2],
    good: &[bool; PINS],
) -> f64 {
    let mut total = 0.0;
    for (configuration, &weight) in law.iter().enumerate() {
        let value = |site: usize| {
            if position_of[site] == NONE {
                outside[site]
            } else {
                digit(configuration, position_of[site])
            }
        };
        if !good[value(pins[0]) * VALUES + value(pins[1])] {
            total += weight;
        }
    }
    total
}

fn evaluate(
    part: &Part,
    sample: &Sample,
    case: &Case,
    hamming: &[i64],
    record: &mut SolverRecord,
) -> CaseReport {
    let length = case.length;
    assert!(length >= part.block && length + 2 <= RING);
    let states = VALUES.pow(length as u32);
    let site_of: Vec<usize> = (0..length).map(|position| (case.start + position) % RING).collect();
    let mut position_of = [NONE; RING];
    for (position, &site) in site_of.iter().enumerate() {
        position_of[site] = position;
    }
    let left_site = (case.start + RING - 1) % RING;
    let right_site = (case.start + length) % RING;
    let law = arc_law(&sample.model, length, case.first[left_site], case.first[right_site]);
    let law_prime = arc_law(&sample.model, length, case.second[left_site], case.second[right_site]);
    let (plan, cost) = checked_transport(&law, &law_prime, hamming, record);
    if part.block == 1 && length == 1 {
        record.check_tv(cost, &law, &law_prime);
    }
    // Recorded only: the same problem with the two laws exchanged. Its plan, transposed, is again a
    // minimizing coupling of the two laws, and often another one.
    let (exchanged, exchanged_cost) = checked_transport(&law_prime, &law, hamming, record);
    record.largest_exchange_error = record.largest_exchange_error.max((cost - exchanged_cost).abs());

    // rho for the couplings: 1 on D_0, 0 on the other sites off Lambda.
    let mut rho = [[0.0f64; RING]; COUPLING_KINDS];
    for site in 0..RING {
        if position_of[site] == NONE && case.first[site] != case.second[site] {
            for kind in 0..COUPLING_KINDS {
                rho[kind][site] = 1.0;
            }
        }
    }
    let mut sum_inside = [0.0f64; 2];
    for (position, &site) in site_of.iter().enumerate() {
        let power = VALUES.pow(position as u32);
        // Mass of the pairs of configurations that differ at this position. The condition is
        // symmetric, so the transposed plan needs no transposition here.
        let mut differing = [0.0f64; 2];
        let mut marginal = [0.0f64; VALUES];
        let mut marginal_prime = [0.0f64; VALUES];
        for row in 0..states {
            let value = row / power % VALUES;
            marginal[value] += law[row];
            marginal_prime[value] += law_prime[row];
            for column in 0..states {
                if column / power % VALUES != value {
                    differing[0] += plan.flow[row * states + column];
                    differing[1] += exchanged.flow[row * states + column];
                }
            }
        }
        rho[MINIMIZING][site] = differing[0];
        rho[EXCHANGED][site] = differing[1];
        rho[INDEPENDENT][site] =
            1.0 - (0..VALUES).map(|value| marginal[value] * marginal_prime[value]).sum::<f64>();
        let site_distance = total_variation(&marginal, &marginal_prime);
        for index in 0..2 {
            sum_inside[index] += differing[index];
            record.least_site_slack = record.least_site_slack.min(differing[index] - site_distance);
        }
    }
    record.largest_sum_error = record
        .largest_sum_error
        .max((sum_inside[0] - cost).abs())
        .max((sum_inside[1] - exchanged_cost).abs());

    // The blocks of J and (B1).
    let constant = sample.good.constant;
    let size = part.block as f64;
    let mut blocks = Vec::new();
    for offset in 0..=length - part.block {
        let sites: Vec<usize> = (0..part.block).map(|index| site_of[offset + index]).collect();
        let pins = [(sites[0] + RING - 1) % RING, (sites[part.block - 1] + 1) % RING];
        let beta = [
            bad_pin_probability(&law, &case.first, &position_of, pins, &sample.good.good),
            bad_pin_probability(&law_prime, &case.second, &position_of, pins, &sample.good.good),
        ];
        let pins_outside = position_of[pins[0]] == NONE && position_of[pins[1]] == NONE;
        let pins_equal = case.first[pins[0]] == case.second[pins[0]]
            && case.first[pins[1]] == case.second[pins[1]];
        let eta = if pins_outside && pins_equal { 0.0 } else { (beta[0] + beta[1]).min(1.0) };
        let mut left = [0.0; COUPLING_KINDS];
        let mut right = [0.0; COUPLING_KINDS];
        for kind in 0..COUPLING_KINDS {
            left[kind] = sites.iter().map(|&site| rho[kind][site]).sum();
            right[kind] = constant * (rho[kind][pins[0]] + rho[kind][pins[1]]) + size * eta;
        }
        blocks.push(BlockReport { sites, pins, beta, eta, left, right });
    }

    // (B2).
    let theta = sample.good.theta;
    let reach = part.reach as f64;
    let mut rates = Vec::new();
    for &site in &site_of {
        for &fraction in &RATE_FRACTIONS {
            let rate = fraction * (1.0 / theta).ln() / reach;
            let factor = 1.0 - theta * (rate * reach).exp();
            let mut right = 0.0;
            for other in 0..RING {
                if position_of[other] == NONE && case.first[other] != case.second[other] {
                    right += (-rate * cyclic_distance(other, site) as f64).exp();
                }
            }
            for block in &blocks {
                let distance =
                    block.sites.iter().map(|&member| cyclic_distance(site, member)).min().unwrap();
                right += size * block.eta * (-rate * distance as f64).exp();
            }
            let mut left = [0.0; COUPLING_KINDS];
            for kind in 0..COUPLING_KINDS {
                left[kind] = factor * rho[kind][site];
            }
            rates.push(RateReport { site, fraction, rate, factor, left, right });
        }
    }
    let neighbors_equal = case.first[left_site] == case.second[left_site]
        && case.first[right_site] == case.second[right_site];
    CaseReport { cost, neighbors_equal, rho, blocks, rates }
}

// ---------------------------------------------------------------------------------------------
// Counting.

const COUPLING_NAMES: [&str; COUPLING_KINDS] = [
    "the minimizing coupling",
    "the independent coupling",
    "the second minimizing coupling (laws exchanged; recorded only)",
];

#[derive(Clone, Copy)]
struct Tally {
    tested: u64,
    failures: u64,
    least_margin: f64,
    /// Left side above NONTRIVIAL.
    nontrivial: u64,
    /// Smallest margin among those.
    least_nontrivial_margin: f64,
    /// Margin below NEAR_MARGIN.
    near: u64,
    /// Of those, left side above NONTRIVIAL.
    near_nontrivial: u64,
}

impl Tally {
    fn new() -> Self {
        Tally {
            tested: 0,
            failures: 0,
            least_margin: f64::INFINITY,
            nontrivial: 0,
            least_nontrivial_margin: f64::INFINITY,
            near: 0,
            near_nontrivial: 0,
        }
    }

    /// Records left <= right. Returns true if it fails by more than the tolerance (or is not a number).
    fn add(&mut self, left: f64, right: f64) -> bool {
        let margin = right - left;
        self.tested += 1;
        if !(margin >= self.least_margin) {
            self.least_margin = margin;
        }
        if left > NONTRIVIAL {
            self.nontrivial += 1;
            if !(margin >= self.least_nontrivial_margin) {
                self.least_nontrivial_margin = margin;
            }
        }
        if margin < NEAR_MARGIN {
            self.near += 1;
            if left > NONTRIVIAL {
                self.near_nontrivial += 1;
            }
        }
        let failed = !(margin >= -TOLERANCE);
        if failed {
            self.failures += 1;
        }
        failed
    }

    fn merge(&mut self, other: &Tally) {
        self.tested += other.tested;
        self.failures += other.failures;
        if !(other.least_margin >= self.least_margin) {
            self.least_margin = other.least_margin;
        }
        self.nontrivial += other.nontrivial;
        if !(other.least_nontrivial_margin >= self.least_nontrivial_margin) {
            self.least_nontrivial_margin = other.least_nontrivial_margin;
        }
        self.near += other.near;
        self.near_nontrivial += other.near_nontrivial;
    }
}

/// (B1) for the blocks with eta_B = 0 and a left side above NONTRIVIAL. There the inequality is the
/// contraction sum over B of rho <= c (rho(y_1) + rho(y_2)), and left/right shows how much of it is
/// used. Reporting only.
#[derive(Clone, Copy)]
struct Contraction {
    count: u64,
    largest_ratio: f64,
    ratio_sum: f64,
}

impl Contraction {
    fn new() -> Self {
        Contraction { count: 0, largest_ratio: 0.0, ratio_sum: 0.0 }
    }

    fn add(&mut self, left: f64, right: f64) {
        let ratio = left / right;
        self.count += 1;
        self.ratio_sum += ratio;
        if !(ratio <= self.largest_ratio) {
            self.largest_ratio = ratio;
        }
    }

    fn merge(&mut self, other: &Contraction) {
        self.count += other.count;
        self.ratio_sum += other.ratio_sum;
        if !(other.largest_ratio <= self.largest_ratio) {
            self.largest_ratio = other.largest_ratio;
        }
    }
}

struct Group {
    attempts: u64,
    kept: u64,
    few_pins: u64,
    theta_large: u64,
    theta_zero: u64,
    strong_drawn: u64,
    strong_kept: u64,
    sizes: [u64; PINS + 1],
    thetas: Vec<f64>,
    cases: u64,
    neighbors_equal: u64,
    blocks: u64,
    eta_positive: u64,
    eta_one: u64,
    alarm_cases: u64,
    largest_beta: f64,
    largest_rho: f64,
    largest_cost: f64,
    /// Cases in which the two minimizing couplings have different rho.
    different_cases: u64,
    largest_rho_difference: f64,
    /// Indexed by the coupling.
    block_tally: [Tally; COUPLING_KINDS],
    rate_tally: [Tally; COUPLING_KINDS],
    /// (B1), minimizing coupling, by the number of sites of Lambda.
    by_length: [Tally; 5],
    contraction: [Contraction; 5],
    failure_counts: [usize; COUPLING_KINDS],
    failure_reports: Vec<String>,
    example: String,
}

impl Group {
    fn new() -> Self {
        Group {
            attempts: 0,
            kept: 0,
            few_pins: 0,
            theta_large: 0,
            theta_zero: 0,
            strong_drawn: 0,
            strong_kept: 0,
            sizes: [0; PINS + 1],
            thetas: Vec::new(),
            cases: 0,
            neighbors_equal: 0,
            blocks: 0,
            eta_positive: 0,
            eta_one: 0,
            alarm_cases: 0,
            largest_beta: 0.0,
            largest_rho: 0.0,
            largest_cost: 0.0,
            different_cases: 0,
            largest_rho_difference: 0.0,
            block_tally: [Tally::new(); COUPLING_KINDS],
            rate_tally: [Tally::new(); COUPLING_KINDS],
            by_length: [Tally::new(); 5],
            contraction: [Contraction::new(); 5],
            failure_counts: [0; COUPLING_KINDS],
            failure_reports: Vec::new(),
            example: String::new(),
        }
    }

    fn absorb(&mut self, part: &Part, seed: u64, sample: &Sample, case: &Case, report: &CaseReport) {
        self.cases += 1;
        if report.neighbors_equal {
            self.neighbors_equal += 1;
        }
        self.largest_cost = self.largest_cost.max(report.cost);
        let mut difference = 0.0f64;
        for position in 0..case.length {
            let site = (case.start + position) % RING;
            self.largest_rho = self.largest_rho.max(report.rho[MINIMIZING][site]);
            difference =
                difference.max((report.rho[MINIMIZING][site] - report.rho[EXCHANGED][site]).abs());
        }
        self.largest_rho_difference = self.largest_rho_difference.max(difference);
        if difference > DIFFERENT {
            self.different_cases += 1;
        }

        let mut alarm = false;
        let mut failed: [Vec<String>; COUPLING_KINDS] = [Vec::new(), Vec::new(), Vec::new()];
        for block in &report.blocks {
            self.blocks += 1;
            if block.eta > 0.0 {
                self.eta_positive += 1;
            }
            if block.eta >= 1.0 {
                self.eta_one += 1;
            }
            if block.beta[0] > ALARM || block.beta[1] > ALARM {
                alarm = true;
            }
            self.largest_beta = self.largest_beta.max(block.beta[0]).max(block.beta[1]);
            self.by_length[case.length].add(block.left[MINIMIZING], block.right[MINIMIZING]);
            if block.eta == 0.0 && block.left[MINIMIZING] > NONTRIVIAL {
                self.contraction[case.length].add(block.left[MINIMIZING], block.right[MINIMIZING]);
            }
            for kind in 0..COUPLING_KINDS {
                if self.block_tally[kind].add(block.left[kind], block.right[kind]) {
                    failed[kind].push(format!(
                        "(B1) FAILS for the block {:?} with pin sites {:?}: left side {:?}, right side \
                         {:?}, eta_B = {:?}",
                        block.sites, block.pins, block.left[kind], block.right[kind], block.eta
                    ));
                }
            }
        }
        if alarm {
            self.alarm_cases += 1;
        }
        for rate in &report.rates {
            for kind in 0..COUPLING_KINDS {
                if self.rate_tally[kind].add(rate.left[kind], rate.right) {
                    failed[kind].push(format!(
                        "(B2) FAILS for x_0 = {} and t = {}: eps = {:?}, c_0 = {:?}, left side {:?}, \
                         right side {:?}",
                        rate.site, rate.fraction, rate.rate, rate.factor, rate.left[kind], rate.right
                    ));
                }
            }
        }
        // The independent coupling is expected to fail; its failures are counted, not listed.
        for kind in [MINIMIZING, EXCHANGED] {
            if failed[kind].is_empty() || self.failure_counts[kind] == FAILURE_REPORTS {
                continue;
            }
            self.failure_counts[kind] += 1;
            let mut text = format!("  FAILURE of {} (stream seed {seed:#018x})\n", COUPLING_NAMES[kind]);
            for line in &failed[kind] {
                text += &format!("    {line}\n");
            }
            text += &describe_sample(sample);
            text += &describe_case(part, case, report, true);
            self.failure_reports.push(text);
        }
    }
}

fn pin_name(pin: usize) -> String {
    format!("({},{})", pin / VALUES, pin % VALUES)
}

fn describe_sample(sample: &Sample) -> String {
    let mut text = format!(
        "    sample: draw {} of the stream, generator state before it {:#018x}\n",
        sample.attempt, sample.state_before
    );
    text += &format!("      phi = {:?}\n", sample.model.phi);
    for row in 0..VALUES {
        text += &format!("      psi[{row}] = {:?}\n", sample.model.psi[row]);
    }
    text += &match sample.strong {
        Some((first, second)) => format!("      factor 8 on the pair of values ({first},{second})\n"),
        None => "      no factor 8\n".to_string(),
    };
    let order: Vec<String> = sample.order.iter().map(|&pin| pin_name(pin)).collect();
    let good: Vec<String> =
        (0..PINS).filter(|&pin| sample.good.good[pin]).map(pin_name).collect();
    text += &format!(
        "      pins (left value, right value) in the order of the greedy rule: {}\n",
        order.join(" ")
    );
    text += &format!(
        "      good pins: {}; c = {:?}, theta = {:?}\n",
        good.join(" "),
        sample.good.constant,
        sample.good.theta
    );
    text
}

/// Text for one case. With `exact` the numbers are printed with all their digits.
fn describe_case(part: &Part, case: &Case, report: &CaseReport, exact: bool) -> String {
    let sites: Vec<usize> = (0..case.length).map(|position| (case.start + position) % RING).collect();
    let show = |values: &[usize; RING]| -> String {
        (0..RING)
            .map(|site| if sites.contains(&site) { '.' } else { char::from(b'0' + values[site] as u8) })
            .collect()
    };
    let number = |value: f64| if exact { format!("{value:?}") } else { format!("{value:.6}") };
    let on_lambda = |kind: usize| -> String {
        sites
            .iter()
            .map(|&site| format!("{}: {}", site, number(report.rho[kind][site])))
            .collect::<Vec<_>>()
            .join(", ")
    };
    let verdict = |left: f64, right: f64| if right - left >= -TOLERANCE { "" } else { " (fails)" };
    let mut text = format!(
        "    case: Lambda = sites {:?}; s = {}, s' = {} (site 0 first, a dot for a site of Lambda)\n",
        sites,
        show(&case.first),
        show(&case.second)
    );
    text += &format!("      transport cost {}\n", number(report.cost));
    text += &format!("      rho (site: value), minimizing coupling:        {}\n", on_lambda(MINIMIZING));
    text += &format!("      rho, second minimizing coupling:               {}\n", on_lambda(EXCHANGED));
    text += &format!("      rho, independent coupling:                     {}\n", on_lambda(INDEPENDENT));
    for block in &report.blocks {
        text += &format!(
            "      block {:?}, pin sites {:?}: beta(s) = {}, beta(s') = {}, eta = {}\n",
            block.sites,
            block.pins,
            number(block.beta[0]),
            number(block.beta[1]),
            number(block.eta)
        );
        text += &format!(
            "        (B1) minimizing {} <= {}{}; second minimizing {} <= {}{}; independent {} <= {}{}\n",
            number(block.left[MINIMIZING]),
            number(block.right[MINIMIZING]),
            verdict(block.left[MINIMIZING], block.right[MINIMIZING]),
            number(block.left[EXCHANGED]),
            number(block.right[EXCHANGED]),
            verdict(block.left[EXCHANGED], block.right[EXCHANGED]),
            number(block.left[INDEPENDENT]),
            number(block.right[INDEPENDENT]),
            verdict(block.left[INDEPENDENT], block.right[INDEPENDENT])
        );
    }
    for &site in &sites {
        let entries: Vec<String> = report
            .rates
            .iter()
            .filter(|rate| rate.site == site)
            .map(|rate| {
                format!(
                    "t = {}: {} <= {}{}",
                    rate.fraction,
                    number(rate.left[MINIMIZING]),
                    number(rate.right),
                    verdict(rate.left[MINIMIZING], rate.right)
                )
            })
            .collect();
        text += &format!(
            "      (B2), minimizing, b = {}, n_* = {}, x_0 = {}: {}\n",
            part.block,
            part.reach,
            site,
            entries.join("; ")
        );
    }
    text
}

fn run_group(
    part: &Part,
    coupling: f64,
    seed: u64,
    hamming: &[Vec<i64>],
    record: &mut SolverRecord,
    with_example: bool,
) -> Group {
    let mut generator = SplitMix64::new(seed);
    let mut group = Group::new();
    while group.kept < KEPT_SAMPLES && group.attempts < ATTEMPT_LIMIT {
        group.attempts += 1;
        let state_before = generator.state;
        let (model, strong) = draw_model(&mut generator, coupling);
        let order = draw_order(&mut generator);
        let good = build_good_set(&model, part, &order, &hamming[part.block], record);
        if strong.is_some() {
            group.strong_drawn += 1;
        }
        if good.size < 2 {
            group.few_pins += 1;
            continue;
        }
        if good.theta >= THETA_LIMIT {
            group.theta_large += 1;
            continue;
        }
        if good.theta == 0.0 {
            group.theta_zero += 1;
            continue;
        }
        group.kept += 1;
        if strong.is_some() {
            group.strong_kept += 1;
        }
        group.sizes[good.size] += 1;
        group.thetas.push(good.theta);
        let sample = Sample { attempt: group.attempts, state_before, model, strong, order, good };
        if with_example && group.kept == 1 {
            group.example += &describe_sample(&sample);
        }
        for &length in &part.lengths {
            let case = draw_case(&mut generator, length);
            let report = evaluate(part, &sample, &case, &hamming[length], record);
            group.absorb(part, seed, &sample, &case, &report);
            if with_example && group.kept == 1 {
                group.example += &describe_case(part, &case, &report, false);
            }
        }
    }
    group
}

fn print_tally(label: &str, tally: &Tally) {
    println!(
        "    {label} tested {}, failures {}, smallest margin {:.3e} ({:.3e} among the {} with left side > \
         {NONTRIVIAL:e}); margin < {NEAR_MARGIN} in {} ({} of them with left side > {NONTRIVIAL:e})",
        tally.tested,
        tally.failures,
        tally.least_margin,
        tally.least_nontrivial_margin,
        tally.nontrivial,
        tally.near,
        tally.near_nontrivial
    );
}

fn print_group(part: &Part, coupling: f64, seed: u64, group: &Group) {
    println!(" g = {coupling} (stream seed {seed:#018x})");
    println!(
        "  samples: drawn {}, kept {}; discarded: fewer than 2 good pins {}, theta >= {THETA_LIMIT} {}, \
         theta = 0 {}",
        group.attempts, group.kept, group.few_pins, group.theta_large, group.theta_zero
    );
    if group.kept < KEPT_SAMPLES {
        println!(
            "  INCOMPLETE: the limit of {ATTEMPT_LIMIT} draws was reached before {KEPT_SAMPLES} samples \
             were kept"
        );
    }
    println!(
        "  factor 8: in {} of the {} draws, in {} of the {} kept samples",
        group.strong_drawn, group.attempts, group.strong_kept, group.kept
    );
    let sizes: Vec<String> =
        (2..=PINS).map(|size| format!("{}: {}", size, group.sizes[size])).collect();
    println!(
        "  number of good pins of the kept samples (number: samples): {}; fewer than 9 in {} of {}",
        sizes.join(", "),
        group.kept - group.sizes[PINS],
        group.kept
    );
    let mut thetas = group.thetas.clone();
    thetas.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if !thetas.is_empty() {
        let middle = thetas.len() / 2;
        let median =
            if thetas.len() % 2 == 0 { 0.5 * (thetas[middle - 1] + thetas[middle]) } else { thetas[middle] };
        println!(
            "  theta: min {:.6}, median {:.6}, max {:.6}",
            thetas[0],
            median,
            thetas[thetas.len() - 1]
        );
    }
    println!(
        "  cases {}; s = s' on both neighbors of Lambda (equal laws, rho = 0 on Lambda) in {}",
        group.cases, group.neighbors_equal
    );
    println!(
        "  blocks {}; eta_B > 0 for {} (eta_B = 1 for {}); cases with some beta_B > {ALARM}: {}; largest \
         beta_B {:.6}",
        group.blocks, group.eta_positive, group.eta_one, group.alarm_cases, group.largest_beta
    );
    println!(
        "  largest rho on Lambda {:.6}; largest transport cost {:.6}",
        group.largest_rho, group.largest_cost
    );
    println!("  minimizing coupling:");
    print_tally("(B1)", &group.block_tally[MINIMIZING]);
    for length in 1..=4 {
        let tally = &group.by_length[length];
        if tally.tested == 0 {
            continue;
        }
        let contraction = &group.contraction[length];
        println!(
            "         k = {}: tested {}, failures {}, smallest margin {:.3e}, margin < {NEAR_MARGIN} in {}; \
             blocks with eta_B = 0 and left side > {NONTRIVIAL:e}: {}, left/right at most {:.6}, mean {:.4}",
            length,
            tally.tested,
            tally.failures,
            tally.least_margin,
            tally.near,
            contraction.count,
            contraction.largest_ratio,
            if contraction.count > 0 { contraction.ratio_sum / contraction.count as f64 } else { 0.0 }
        );
    }
    print_tally("(B2)", &group.rate_tally[MINIMIZING]);
    println!("  independent coupling:");
    print_tally("(B1)", &group.block_tally[INDEPENDENT]);
    print_tally("(B2)", &group.rate_tally[INDEPENDENT]);
    println!(
        "  second minimizing coupling (the two laws exchanged; recorded only, not in the registration): rho \
         differs from the first by more than {DIFFERENT:e} in {} of {} cases, at most by {:.3e}",
        group.different_cases, group.cases, group.largest_rho_difference
    );
    print_tally("(B1)", &group.block_tally[EXCHANGED]);
    print_tally("(B2)", &group.rate_tally[EXCHANGED]);
    for text in &group.failure_reports {
        print!("{text}");
    }
    if !group.example.is_empty() {
        println!("  EXAMPLE: the first kept sample of part {} at this g", part.number);
        print!("{}", group.example);
    }
}

// ---------------------------------------------------------------------------------------------
// Self-test of the solver and of the laws.

fn random_law(generator: &mut SplitMix64, size: usize, lattice: bool) -> Vec<f64> {
    loop {
        let weights: Vec<f64> = (0..size)
            .map(|_| if lattice { generator.below(4) as f64 } else { generator.uniform() })
            .collect();
        let total: f64 = weights.iter().sum();
        if total > 0.0 {
            return weights.iter().map(|weight| weight / total).collect();
        }
    }
}

/// Conditional law on the arc from the weight of the whole ring, prod phi * prod psi over all 7
/// sites and all 7 bonds, with `outside` off the arc. For the self-test of `arc_law`.
fn ring_conditional_law(model: &Model, start: usize, length: usize, outside: &[usize; RING]) -> Vec<f64> {
    let states = VALUES.pow(length as u32);
    let mut law = Vec::with_capacity(states);
    for configuration in 0..states {
        let mut values = *outside;
        for position in 0..length {
            values[(start + position) % RING] = digit(configuration, position);
        }
        let mut weight = 1.0;
        for site in 0..RING {
            weight *= model.phi[values[site]] * model.psi[values[site]][values[(site + 1) % RING]];
        }
        law.push(weight);
    }
    let total: f64 = law.iter().sum();
    law.iter().map(|weight| weight / total).collect()
}

fn self_test(seed: u64, hamming: &[Vec<i64>]) -> bool {
    let mut generator = SplitMix64::new(seed);
    let mut record = SolverRecord::new();
    let mut pass = true;
    println!("SELF-TEST of the transport solver and of the laws (stream seed {seed:#018x})");

    // A problem solved by hand.
    {
        let supply = [0.5, 0.5, 0.0];
        let demand = [0.0, 0.5, 0.5];
        let cost: Vec<i64> = (0..9).map(|cell: i64| (cell / 3 - cell % 3).abs()).collect();
        let (_, value) = checked_transport(&supply, &demand, &cost, &mut record);
        println!(
            "  by hand: supply (1/2, 1/2, 0), demand (0, 1/2, 1/2), cost |i - j|: optimum 1, solver {value:?}"
        );
        pass &= value == 1.0;
    }

    // Enumeration of all vertices, random integer costs in 0..=4. Half of the problems have laws
    // with entries k/total, k in 0..=3, which gives zero entries and degenerate vertices.
    for &(rows, columns, problems) in &[(3usize, 3usize, 3000u32), (3, 4, 1000), (4, 4, 300)] {
        let mut largest = 0.0f64;
        for _ in 0..problems {
            let lattice = generator.uniform() < 0.5;
            let supply = random_law(&mut generator, rows, lattice);
            let demand = random_law(&mut generator, columns, lattice);
            let cost: Vec<i64> = (0..rows * columns).map(|_| generator.below(5) as i64).collect();
            let (_, value) = checked_transport(&supply, &demand, &cost, &mut record);
            largest = largest.max((value - brute_force_minimum(&supply, &demand, &cost)).abs());
        }
        println!(
            "  enumeration of all vertices, {rows} x {columns}, random integer costs: {problems} problems, \
             largest difference {largest:.3e}"
        );
        pass &= largest <= 1e-12;
    }

    // Product laws: the Hamming transport cost is the sum of the total variation distances of the sites.
    for sites in 1..=4usize {
        let states = VALUES.pow(sites as u32);
        let mut largest = 0.0f64;
        let problems = 40;
        for _ in 0..problems {
            let mut site_laws = Vec::new();
            let mut site_laws_prime = Vec::new();
            let mut expected = 0.0;
            for _ in 0..sites {
                let first = random_law(&mut generator, VALUES, false);
                let second = if generator.uniform() < 0.3 {
                    first.clone()
                } else {
                    random_law(&mut generator, VALUES, false)
                };
                expected += total_variation(&first, &second);
                site_laws.push(first);
                site_laws_prime.push(second);
            }
            let product = |laws: &Vec<Vec<f64>>| -> Vec<f64> {
                (0..states)
                    .map(|configuration| {
                        (0..sites).map(|position| laws[position][digit(configuration, position)]).product()
                    })
                    .collect()
            };
            let (_, value) = checked_transport(
                &product(&site_laws),
                &product(&site_laws_prime),
                &hamming[sites],
                &mut record,
            );
            largest = largest.max((value - expected).abs());
        }
        println!(
            "  product laws on {states} points, Hamming cost, against the sum of site distances: {problems} \
             problems, largest difference {largest:.3e}"
        );
        pass &= largest <= 1e-12;
    }

    // Laws of the model: equal laws cost exactly 0; the cost is symmetric; and it lies between the
    // total variation distance and the number of sites times that distance.
    let mut zero = 0;
    let mut zero_tested = 0;
    let mut largest_asymmetry = 0.0f64;
    let mut bounds_hold = true;
    for sites in 1..=4usize {
        for _ in 0..25 {
            let coupling = COUPLINGS[generator.below(COUPLINGS.len())];
            let (model, _) = draw_model(&mut generator, coupling);
            let law = arc_law(&model, sites, generator.below(VALUES), generator.below(VALUES));
            let other = arc_law(&model, sites, generator.below(VALUES), generator.below(VALUES));
            let (_, same) = checked_transport(&law, &law, &hamming[sites], &mut record);
            zero_tested += 1;
            if same == 0.0 {
                zero += 1;
            }
            let (_, forward) = checked_transport(&law, &other, &hamming[sites], &mut record);
            let (_, backward) = checked_transport(&other, &law, &hamming[sites], &mut record);
            largest_asymmetry = largest_asymmetry.max((forward - backward).abs());
            let distance = total_variation(&law, &other);
            bounds_hold &= forward >= distance - 1e-12 && forward <= sites as f64 * distance + 1e-12;
        }
    }
    println!(
        "  laws of the model on 3, 9, 27, 81 points: equal laws cost exactly 0 in {zero} of {zero_tested}; \
         largest |cost(p,q) - cost(q,p)| {largest_asymmetry:.3e}; TV <= cost <= k TV: {}",
        if bounds_hold { "holds" } else { "VIOLATED" }
    );
    pass &= zero == zero_tested && largest_asymmetry <= 1e-12 && bounds_hold;

    // The laws on arcs against the weight of the whole ring.
    {
        let mut largest = 0.0f64;
        let mut mirror = true;
        let problems = 400;
        for _ in 0..problems {
            let coupling = COUPLINGS[generator.below(COUPLINGS.len())];
            let (model, _) = draw_model(&mut generator, coupling);
            let length = 1 + generator.below(4);
            let start = generator.below(RING);
            let mut outside = [0usize; RING];
            for entry in outside.iter_mut() {
                *entry = generator.below(VALUES);
            }
            let left = outside[(start + RING - 1) % RING];
            let right = outside[(start + length) % RING];
            let direct = ring_conditional_law(&model, start, length, &outside);
            let law = arc_law(&model, length, left, right);
            for (first, second) in direct.iter().zip(&law) {
                largest = largest.max((first - second).abs());
            }
            // One site: exchanging the two pin values gives the same numbers, bit for bit.
            mirror &= arc_law(&model, 1, left, right) == arc_law(&model, 1, right, left);
        }
        println!(
            "  laws on arcs of 1 to 4 sites against the conditional law from the weight of the whole ring: \
             {problems} problems, largest difference {largest:.3e}; one site, pins exchanged, equal bit for \
             bit: {}",
            if mirror { "yes" } else { "NO" }
        );
        pass &= largest <= 1e-13 && mirror;
    }

    println!(
        "  certificates: {} solutions, {} rejected; largest duality gap {:.3e}, largest marginal error {:.3e}, \
         largest u + v - cost {}, smallest flow {:?}",
        record.solves,
        record.failures,
        record.largest_gap,
        record.largest_marginal_error,
        record.largest_dual_excess,
        record.least_flow
    );
    pass &= record.failures == 0;
    println!("  SELF-TEST: {}", if pass { "PASS" } else { "FAIL" });
    pass
}

// ---------------------------------------------------------------------------------------------

fn main() {
    let clock = Instant::now();
    println!("YM-GLUE8s part B: Lemma 1 by exact optimal transport");
    println!("registration: ledger/evidence/YM-GLUE8s/REGISTRATION.md, part B, predictions 5 and 6");
    println!(
        "ring of {RING} sites, values 0, 1, 2; generator SplitMix64, master seed {MASTER_SEED:#018x}; the stream \
         seeds are its successive outputs"
    );
    println!(
        "{KEPT_SAMPLES} kept samples for each part and g, {CASES_PER_SAMPLE} cases for each sample; tolerance \
         {TOLERANCE:e} absolute; margin = right side - left side"
    );
    println!(
        "transport: primal-dual (Hungarian) method, integer duals; each solution is accepted only with \
         u + v <= cost, duality gap < {GAP_LIMIT:e}, marginal error <= {MARGINAL_LIMIT:e}, flow >= 0"
    );
    println!("readings of the registration where it leaves a choice:");
    println!("  phi and the six entries of u are uniform and independent;");
    println!(
        "  the factor {STRONG_FACTOR} goes to one of the six unordered pairs of values, uniform, equal values \
         included, and keeps psi symmetric;"
    );
    println!("  the 9 pins are put in a uniform random order; the arc Lambda starts at a uniform site;");
    println!("  s and s' are drawn together and redrawn together until they differ at some site off Lambda;");
    println!("  part 2: the fourth case is a second arc of 4 sites with new s, s';");
    println!(
        "  a sample with theta = 0 is discarded and counted (eps is not defined); this occurs in part 1, when \
         the good pins are (l,r) and (r,l), which have the same block law;"
    );
    println!("  |y - x_0| is the distance on the ring; the median of 300 values is the mean of the two middle ones.");
    println!();

    let mut seeder = SplitMix64::new(MASTER_SEED);
    let hamming: Vec<Vec<i64>> = (0..=4).map(hamming_matrix).collect();
    if !self_test(seeder.next_u64(), &hamming) {
        println!("The self-test failed. Nothing else is reported.");
        std::process::exit(1);
    }

    let mut record = SolverRecord::new();
    // [part][coupling]
    let mut block_total = [[Tally::new(); COUPLING_KINDS]; 2];
    let mut rate_total = [[Tally::new(); COUPLING_KINDS]; 2];
    let mut contraction_total = Contraction::new();
    let mut kept_total = 0u64;
    let mut proper_total = 0u64;
    let mut cases_total = 0u64;
    let mut different_total = 0u64;
    let mut zero_total = [0u64; 2];
    let mut incomplete = false;
    for (index, part) in PARTS.iter().enumerate() {
        println!();
        println!(
            "PART {}: blocks = {}, b = {}, n_* = {}, cbar = {}; arcs of k = {:?} sites",
            part.number, part.blocks, part.block, part.reach, part.bound, part.lengths
        );
        for &coupling in &COUPLINGS {
            let seed = seeder.next_u64();
            let group = run_group(part, coupling, seed, &hamming, &mut record, coupling == 0.8);
            print_group(part, coupling, seed, &group);
            for kind in 0..COUPLING_KINDS {
                block_total[index][kind].merge(&group.block_tally[kind]);
                rate_total[index][kind].merge(&group.rate_tally[kind]);
            }
            for length in 1..=4 {
                contraction_total.merge(&group.contraction[length]);
            }
            kept_total += group.kept;
            proper_total += group.kept - group.sizes[PINS];
            cases_total += group.cases;
            different_total += group.different_cases;
            zero_total[index] += group.theta_zero;
            incomplete |= group.kept < KEPT_SAMPLES;
        }
    }

    let both_parts = |totals: &[[Tally; COUPLING_KINDS]; 2], kind: usize| -> Tally {
        let mut sum = totals[0][kind];
        sum.merge(&totals[1][kind]);
        sum
    };
    let minimizing_blocks = both_parts(&block_total, MINIMIZING);
    let minimizing_rates = both_parts(&rate_total, MINIMIZING);
    let exchanged_blocks = both_parts(&block_total, EXCHANGED);
    let exchanged_rates = both_parts(&rate_total, EXCHANGED);
    println!();
    println!("TOTALS");
    println!(
        "  transport solutions in the main run: {} ({cases_total} of them for the second minimizing coupling; \
         all certified: {}); largest u + v - cost {}; smallest flow {:?}; most augmentations in one problem {}, \
         most dual changes {}",
        record.solves,
        if record.failures == 0 { "yes".to_string() } else { format!("NO, {} rejected", record.failures) },
        record.largest_dual_excess,
        record.least_flow,
        record.most_augmentations,
        record.most_dual_updates
    );
    println!(
        "  total variation cross-checks (part 1: pairs of block laws, and cases with k = 1): {}; largest \
         |sum of rho over Lambda - transport cost| {:.3e}; smallest rho(x) - TV(site laws at x) {:.3e}; \
         largest |cost(p,q) - cost(q,p)| {:.3e}",
        record.tv_checks, record.largest_sum_error, record.least_site_slack, record.largest_exchange_error
    );
    println!(
        "  (B1), minimizing coupling: left side > {NONTRIVIAL:e} in {} of {}; margin < {NEAR_MARGIN} in {} \
         ({} of them with left side > {NONTRIVIAL:e}); smallest margin with left side > {NONTRIVIAL:e}: {:.3e}",
        minimizing_blocks.nontrivial,
        minimizing_blocks.tested,
        minimizing_blocks.near,
        minimizing_blocks.near_nontrivial,
        minimizing_blocks.least_nontrivial_margin
    );
    println!(
        "  (B1), minimizing coupling, blocks with eta_B = 0 and left side > {NONTRIVIAL:e}: {}; left/right at \
         most {:.6}, mean {:.4}",
        contraction_total.count,
        contraction_total.largest_ratio,
        if contraction_total.count > 0 {
            contraction_total.ratio_sum / contraction_total.count as f64
        } else {
            0.0
        }
    );
    println!(
        "  good set smaller than all 9 pins in {proper_total} of {kept_total} kept samples; samples discarded \
         for theta = 0: part 1 {}, part 2 {}",
        zero_total[0], zero_total[1]
    );
    println!(
        "  second minimizing coupling (recorded only): rho differs from the first in {different_total} of \
         {cases_total} cases; (B1) tested {}, failures {}, smallest margin {:.3e}; (B2) tested {}, failures {}, \
         smallest margin {:.3e}",
        exchanged_blocks.tested,
        exchanged_blocks.failures,
        exchanged_blocks.least_margin,
        exchanged_rates.tested,
        exchanged_rates.failures,
        exchanged_rates.least_margin
    );
    if incomplete {
        println!("  INCOMPLETE: at least one part and g did not reach {KEPT_SAMPLES} kept samples");
    }
    println!();
    println!(
        "SOLVER: largest duality gap {:.3e}, largest marginal error {:.3e}, TV cross-check largest error {:.3e}{}",
        record.largest_gap,
        record.largest_marginal_error,
        record.largest_tv_error,
        if record.failures == 0 {
            String::new()
        } else {
            format!("; {} SOLUTIONS REJECTED BY THE CERTIFICATE", record.failures)
        }
    );
    let failures = minimizing_blocks.failures + minimizing_rates.failures;
    let verdict = if record.failures > 0 || incomplete {
        "NOT DECIDED (see above)"
    } else if failures == 0 {
        "PASS"
    } else {
        "FAIL"
    };
    println!(
        "PREDICTION 5 (minimizing coupling): {verdict}; (B1) tested {}, failures {}, smallest margin {:.3e}; \
         (B2) tested {}, failures {}, smallest margin {:.3e}",
        minimizing_blocks.tested,
        minimizing_blocks.failures,
        minimizing_blocks.least_margin,
        minimizing_rates.tested,
        minimizing_rates.failures,
        minimizing_rates.least_margin
    );
    let independent = [block_total[0][INDEPENDENT], block_total[1][INDEPENDENT]];
    println!(
        "PREDICTION 6 (independent coupling fails somewhere): part 1 (B1) failures {} of {}; part 2 (B1) \
         failures {} of {}; {}",
        independent[0].failures,
        independent[0].tested,
        independent[1].failures,
        independent[1].tested,
        if incomplete {
            "NOT DECIDED (see above)"
        } else if independent[0].failures > 0 && independent[1].failures > 0 {
            "PASS"
        } else {
            "FAIL"
        }
    );
    println!("run time {:.2} s", clock.elapsed().as_secs_f64());
}
